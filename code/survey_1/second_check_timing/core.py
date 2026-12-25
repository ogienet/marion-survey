# Measuring dip times.  Two independent routes to the likelihood of a time shift:
#  route A: spline + neighbour/rotation waves + sky/jitter terms fitted to the data OUTSIDE the dips (+-2.5 h around every dip left out),
#           then chi^2(shift) in a window around each dip with a free local straight line;
#  route B: Gaussian process (celerite type, own implementation) + the same linear terms, likelihood with the full covariance.
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import numpy as np, sys, warnings
warnings.filterwarnings('ignore')
import numba as nb
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
sys.path.insert(0, '/home/claude/skeptic/ttv')
from det import *

U1, U2 = 0.25, 0.30                      # quadratic limb darkening, TESS band, about 3300 K dwarf
SH = np.arange(-120., 120.1, 2.0)        # shifts in minutes
PADM = 2.5                               # hours left out of the detrending fit on each side of a dip
LOC = 4.0                                # half width of the local window beyond half the dip (hours)
RSUN_AU = 1 / 215.032
NEED = 0.08                              # days of unmasked data needed on each side of a masked dip (route A)
QMAX = 1.8                               # windows with a worse reduced chi^2 than this are not used (injected and real alike)


# ---------------------------------------------------------------- transit shape
def geometry(P, D, R, M, k):
    """scaled separation and impact parameter that give the total duration D (hours) on a circular orbit"""
    a = (M * (P / 365.25)**2)**(1 / 3.) / (R * RSUN_AU)
    x = a * np.sin(np.pi * D / 24. / P); b2 = (1 + k)**2 - x**2
    return a, np.sqrt(max(b2, 0.0))


def disk(z, k, u1=U1, u2=U2, n=400):
    """light blocked by an opaque disk of radius k at distance z, quadratic limb darkening, direct integration over rings"""
    z = np.atleast_1d(np.abs(z)).astype(float); out = np.zeros(len(z)); tot = np.pi * (1 - u1 / 3 - u2 / 6)
    x = (np.arange(n) + .5) / n * np.pi
    for i, zz in enumerate(z):
        if zz >= 1 + k:
            continue
        if zz < 1e-9:
            zz = 1e-9
        lo, hi = abs(zz - k), min(1., zz + k)
        r = 0.5 * (hi + lo) - 0.5 * (hi - lo) * np.cos(x); w = 0.5 * (hi - lo) * np.sin(x) * np.pi / n
        c = np.clip((zz * zz + r * r - k * k) / (2 * zz * r), -1, 1); mu = np.sqrt(np.maximum(1 - r * r, 0)); I = 1 - u1 * (1 - mu) - u2 * (1 - mu)**2
        s = (I * 2 * r * np.arccos(c) * w).sum()
        if zz < k:                                   # rings fully inside
            rr = (np.arange(200) + .5) / 200 * (k - zz); m2 = np.sqrt(np.maximum(1 - rr * rr, 0)); s += ((1 - u1 * (1 - m2) - u2 * (1 - m2)**2) * 2 * np.pi * rr).sum() * (k - zz) / 200
        out[i] = s / tot
    return out


class Shape:
    """dip shape normalised to 1 at the centre, for one planet and one exposure time; table in time from the centre"""
    def __init__(self, P, D, R, M, depth, exp_d, u=(U1, U2)):
        k = np.sqrt(depth * 1e-6)
        for _ in range(3):                           # radius ratio that gives the stated depth at the centre
            a, b = geometry(P, D, R, M, k); d0 = disk(b, k, *u)[0]; k *= np.sqrt(depth * 1e-6 / d0)
        self.k, self.a, self.b = k, a, b
        self.dt = 0.25 / 1440.; half = D / 48. + exp_d / 2 + 0.004; n = int(np.ceil(half / self.dt)); tau = np.arange(-n, n + 1) * self.dt
        z = np.sqrt((a * np.sin(2 * np.pi * tau / P))**2 + (b * np.cos(2 * np.pi * tau / P))**2)
        f = disk(z, k, *u) / disk(b, k, *u)[0]
        m = max(1, int(round(exp_d / self.dt))) | 1
        self.tab = np.convolve(f, np.ones(m) / m, mode='same'); self.n = n; self.half = n * self.dt


@nb.njit(fastmath=True, cache=False)
def shape_at(tau, tab, n, dt, out):
    for i in range(len(tau)):
        x = tau[i] / dt + n
        if x <= 0 or x >= 2 * n:
            out[i] = 0.
        else:
            j = int(x); f = x - j; out[i] = tab[j] * (1 - f) + tab[j + 1] * f


def shp(tau, sh):
    o = np.empty(len(tau)); shape_at(np.ascontiguousarray(tau), sh.tab, sh.n, sh.dt, o); return o


# ---------------------------------------------------------------- route A
@nb.njit(fastmath=True)
def chi2_local(tau, r, w, sh_d, delta, tab, n, dt, out):
    """chi^2 of  r = c0 + c1 tau - delta m(tau - s)  for every shift s, c0 and c1 free"""
    N = len(tau); s0 = 0.; s1 = 0.; s2 = 0.; tm = 0.
    for i in range(N):
        s0 += w[i]; tm += w[i] * tau[i]
    tm /= s0
    for i in range(N):
        s2 += w[i] * (tau[i] - tm)**2
    for q in range(len(sh_d)):
        a = 0.; b = 0.; c = 0.
        for i in range(N):
            x = (tau[i] - sh_d[q]) / dt + n
            if x <= 0 or x >= 2 * n:
                m = 0.
            else:
                j = int(x); f = x - j; m = tab[j] * (1 - f) + tab[j + 1] * f
            v = r[i] + delta * m
            a += w[i] * v * v; b += w[i] * v; c += w[i] * v * (tau[i] - tm)
        out[q] = a - b * b / s0 - (c * c / s2 if s2 > 0 else 0.)


class RouteA:
    def __init__(self, S, pl, kn=0.9, freqs=(), harm_mod=False, sysm=True, pad=PADM):
        self.S = S; t = S.t; self.e = S.exp; A = [design(S, kn, sysm)]
        if len(freqs):
            tn = (t - t.mean()) / (t[-1] - t[0]) * 2
            for f in freqs:
                u = 2 * np.pi * f * t; A.append(np.c_[np.sin(u), np.cos(u)])
                if harm_mod:
                    A.append(np.c_[tn * np.sin(u), tn * np.cos(u)])
        A = np.hstack(A); self.w = 1 / S.e; self.A = A * self.w[:, None]; self.y = S.y - 1.0; self.pad = pad
        self.real = near(t, pl, pad, S.exp)                      # windows of the known dips
        m, sg, u = fit_out(S, A, ~self.real); self.sig = sg      # scatter per cadence (unit weight)
        r = (S.y - m) * self.w; self.keep = np.abs(r) < 5.0 * sg # high/low points far from the fit outside the dips
        self.keep |= self.real                                   # inside the known windows nothing is cut here
        self.r0 = r
        self.seg = np.cumsum(np.r_[0, np.diff(t) > 0.18])
        self.setbase(~self.real & self.keep)
        self.K = A.shape[1]

    def setbase(self, use):
        self.use = use; Au = self.A[use]; self.G = Au.T @ Au; self.h = Au.T @ (self.y[use] * self.w[use]); self.R = 1e-6 * np.diag(np.maximum(np.diag(self.A.T @ self.A), 1e-9))

    def base(self, win, y):
        """baseline from the cadences in 'use' that are not in the boolean window win"""
        q = win & self.use
        Aw = self.A[q]; G = self.G - Aw.T @ Aw + self.R; h = self.h - Aw.T @ (self.y[q] * self.w[q])
        c = cho_solve(cho_factor(G, check_finite=False), h, check_finite=False)
        return c

    def dips(self, P, T0, D, shape, delta, inject=None, valid=None, other=None, sh=SH):
        """lnL(shift) of every dip of the clock in this sector.  inject: true shift(s) in days of dips put into the data (None: nothing).
        valid: cadences that may be used in the windows (default: all kept).  other: model of other dips to be subtracted from the data."""
        S = self.S; t = S.t; D_ = D / 24.; hw = D_ / 2 + self.pad / 24. + self.e / 2; n = np.round((t - T0) / P); ph = t - T0 - n * P; win = np.abs(ph) < hw
        if not win.any():
            return []
        ok = self.keep if valid is None else valid
        y = self.y if other is None else self.y + other
        try:
            c = self.base(win, y)
        except Exception:
            return []
        lw = D_ / 2 + LOC / 24. + self.e / 2; out = []; sd = sh / 1440.; step = np.median(np.diff(t))
        for k in np.unique(n[win]):
            tc = T0 + k * P; i0, i1 = np.searchsorted(t, [tc - lw, tc + lw]); j = np.arange(i0, i1)[ok[i0:i1]]
            if len(j) < 6:
                continue
            tau = t[j] - tc
            exp_in = D_ / step; nin = (np.abs(tau) < D_ / 2).sum(); rng = D_ / 2 + 1.5 / 24
            if nin < 0.6 * exp_in or (np.abs(tau) < rng).sum() < 0.65 * 2 * rng / step or (tau < -D_ / 2 - .02).sum() < 0.25 * LOC / 24 / step or (tau > D_ / 2 + .02).sum() < 0.25 * LOC / 24 / step:
                continue
            # the spline must be held by unmasked data of the same segment on both sides
            sg_ = self.seg[np.clip(np.searchsorted(t, tc), 0, len(t) - 1)]; fu = self.use & (self.seg == sg_) & ~win
            if (fu & (t > tc - hw - 0.4) & (t < tc)).sum() < NEED / step or (fu & (t < tc + hw + 0.4) & (t > tc)).sum() < NEED / step:
                continue
            r = y[j] - (self.A[j] @ c) / self.w[j]
            if inject is not None:
                r = r - delta * shp(tau - inject, shape)
            o = np.empty(len(sd)); chi2_local(tau, r, self.w[j]**2 / self.sig**2, sd, delta, shape.tab, shape.n, shape.dt, o)
            out.append((int(k), tc, -0.5 * o, o.min() / max(1, len(j) - 2), len(j)))
        return out


# ---------------------------------------------------------------- route B : celerite-type Gaussian process
@nb.njit(fastmath=True)
def gp_factor(t, var, ar, cr, ac, bc, cc, dc):
    """K = sum real terms ar exp(-cr tau) + complex terms exp(-cc tau)(ac cos dc tau + bc sin dc tau) + diag(var). returns U, W, P, d"""
    N = len(t); Jr = len(ar); Jc = len(ac); J = Jr + 2 * Jc
    U = np.empty((N, J)); W = np.empty((N, J)); Ph = np.empty((N, J)); d = np.empty(N); V = np.empty(J); Sm = np.zeros((J, J)); a0 = ar.sum() + ac.sum(); tmp = np.empty(J)
    t0 = t[0]
    for n in range(N):
        dtn = t[n] - t[n - 1] if n > 0 else 0.
        for j in range(Jr):
            U[n, j] = ar[j]; V[j] = 1.; Ph[n, j] = np.exp(-cr[j] * dtn)
        for j in range(Jc):
            q = dc[j] * (t[n] - t0); co = np.cos(q); si = np.sin(q); p = np.exp(-cc[j] * dtn); a = Jr + 2 * j
            U[n, a] = ac[j] * co + bc[j] * si; U[n, a + 1] = ac[j] * si - bc[j] * co; V[a] = co; V[a + 1] = si; Ph[n, a] = p; Ph[n, a + 1] = p
        if n > 0:
            for i in range(J):
                for j in range(J):
                    Sm[i, j] = Ph[n, i] * Ph[n, j] * (Sm[i, j] + d[n - 1] * W[n - 1, i] * W[n - 1, j])
        dn = var[n] + a0
        for i in range(J):
            s = 0.
            for j in range(J):
                s += U[n, j] * Sm[j, i]
            tmp[i] = s
        for i in range(J):
            dn -= tmp[i] * U[n, i]
        d[n] = dn
        for i in range(J):
            W[n, i] = (V[i] - tmp[i]) / dn
    return U, W, Ph, d


@nb.njit(fastmath=True)
def gp_solve(U, W, Ph, d, Y):
    """K^-1 Y for a matrix Y (N x m)"""
    N, J = U.shape; m = Y.shape[1]; Z = Y.copy(); f = np.zeros((J, m))
    for n in range(1, N):
        for j in range(J):
            p = Ph[n, j]; wj = W[n - 1, j]
            for q in range(m):
                f[j, q] = p * (f[j, q] + wj * Z[n - 1, q])
        for j in range(J):
            u = U[n, j]
            for q in range(m):
                Z[n, q] -= u * f[j, q]
    for n in range(N):
        for q in range(m):
            Z[n, q] /= d[n]
    f[:] = 0.
    for n in range(N - 2, -1, -1):
        for j in range(J):
            p = Ph[n + 1, j]; uj = U[n + 1, j]
            for q in range(m):
                f[j, q] = p * (f[j, q] + uj * Z[n + 1, q])
        for j in range(J):
            w = W[n, j]
            for q in range(m):
                Z[n, q] -= w * f[j, q]
    return Z


def sho(sig, w0, Q):
    """simple harmonic oscillator term with standard deviation sig as celerite coefficients (Q > 1/2)"""
    a = sig**2; r = np.sqrt(4 * Q * Q - 1); return a, a / r, w0 / (2 * Q), w0 / (2 * Q) * r


class RouteB:
    """GP with a slow term (Q = 1/sqrt2), a fast exponential-like term and, optionally, a narrow-band term near fq (per day)"""
    def __init__(self, S, pl, freqs=(), fq=None, harm_mod=False, theta=None, sysm=True, pad=2.0, verbose=False):
        self.S = S; t = S.t; self.e = S.exp; self.y = S.y - 1.; self.fq = fq
        A = [np.ones((len(t), 1))]; tn = (t - t.mean()) / (t[-1] - t[0]) * 2
        g = np.where(np.diff(t) > 0.18)[0]; ed = np.r_[0, g + 1, len(t)]
        for a, b in zip(ed[1:-1], ed[2:]):
            c = np.zeros(len(t)); c[a:b] = 1; A.append(c[:, None])          # steps at the data gaps
        if sysm and S.sky is not None:
            A.append(np.c_[zs(S.sky), zs(S.jx), zs(S.jy)])
        for f in freqs:
            u = 2 * np.pi * f * t; A.append(np.c_[np.sin(u), np.cos(u)])
            if harm_mod:
                A.append(np.c_[tn * np.sin(u), tn * np.cos(u)])
        self.A = np.hstack(A); self.real = near(t, pl, pad, S.exp)
        # outliers against a first spline fit
        X = design(S, 0.7, sysm); X = np.hstack([X] + A[-len(freqs) * (2 if harm_mod else 1):]) if len(freqs) else X
        m, sg, u = fit_out(S, X, ~self.real); self.keep = (np.abs((S.y - m) / S.e) < 5 * sg) | self.real; self.sig = sg
        u = self.keep & ~self.real
        s1 = max(np.std((S.y - 1)[u]), 3e-4)
        if theta is None:
            x0 = [np.log(sg), np.log(s1), np.log(2 * np.pi / 3.0), np.log(3e-4), np.log(12.)] + ([np.log(3e-4), np.log(2 * np.pi * fq), np.log(4.)] if fq else [])
            tb = t[u]; yb = self.y[u]; eb = S.e[u]; Ab = self.A[u]

            def obj(x):
                if not (np.abs(x - x0) < 5).all() or x[2] > np.log(2 * np.pi / 0.6) or x[2] < np.log(2 * np.pi / 30.) or x[4] > np.log(400.) or x[4] < np.log(2.) or (fq and (not 0.6 * fq < np.exp(x[6]) / 2 / np.pi < 1.6 * fq or not np.log(1.0) < x[7] < np.log(60.))):
                    return 1e10
                f = gp_factor(tb, (np.exp(x[0]) * eb)**2, *self.terms(x))
                if not (f[3] > 0).all():
                    return 1e10
                Z = gp_solve(*f, np.c_[yb, Ab]); G = Ab.T @ Z[:, 1:] + np.eye(Ab.shape[1]) * 1e-2; v = Ab.T @ Z[:, 0]
                try:
                    c = np.linalg.solve(G, v)
                except Exception:
                    return 1e10
                return 0.5 * (yb @ Z[:, 0] - v @ c) + 0.5 * np.log(f[3]).sum() + 0.5 * np.linalg.slogdet(G)[1]
            q = minimize(obj, x0, method='Nelder-Mead', options=dict(maxfev=260 if fq else 180, xatol=0.03, fatol=0.3, initial_simplex=np.array([x0] + [np.array(x0) + np.eye(len(x0))[i] * 0.5 for i in range(len(x0))])))
            theta = q.x; self.fun = q.fun
            if verbose:
                print('  S%d GP: white %.0f ppm, slow %.0f ppm at %.2f d, fast %.0f ppm %.2f h' % (S.s, np.exp(theta[0]) * 1e6, np.exp(theta[1]) * 1e6, 2 * np.pi / np.exp(theta[2]), np.exp(theta[3]) * 1e6, 24 / np.exp(theta[4])) + (', band %.0f ppm at %.2f/d Q %.1f' % (np.exp(theta[5]) * 1e6, np.exp(theta[6]) / 2 / np.pi, np.exp(theta[7])) if fq else '') + '  (%d evaluations)' % q.nfev, flush=True)
        self.theta = np.array(theta)

    def terms(self, x):
        a, b, c, d = sho(np.exp(x[1]), np.exp(x[2]), 1 / np.sqrt(2)); ac, bc, cc, dc = [a], [b], [c], [d]
        if self.fq:
            a, b, c, d = sho(np.exp(x[5]), np.exp(x[6]), np.exp(x[7])); ac.append(a); bc.append(b); cc.append(c); dc.append(d)
        return np.array([np.exp(2 * x[3])]), np.array([np.exp(x[4])]), np.array(ac), np.array(bc), np.array(cc), np.array(dc)

    def setdata(self, use, y=None):
        """factorise on the cadences 'use'"""
        self.use = use; self.ix = np.where(use)[0]; t = self.S.t[use]; self.tu = t; self.yu = (self.y if y is None else y)[use]; Au = self.A[use]; x = self.theta
        self.F = gp_factor(t, (np.exp(x[0]) * self.S.e[use])**2, *self.terms(x)); Z = gp_solve(*self.F, np.c_[self.yu, Au]); self.KA = Z[:, 1:]; self.Au = Au
        self.Gi = np.linalg.inv(Au.T @ self.KA + np.eye(Au.shape[1]) * 1e-2); self.z = Z[:, 0] - self.KA @ (self.Gi @ (Au.T @ Z[:, 0]))

    def dips(self, P, T0, D, shape, delta, inject=None, sh=SH, half=None):
        t = self.tu; D_ = D / 24.; e = self.e; sd = sh / 1440.; step = np.median(np.diff(t)); n = np.round((t - T0) / P); ph = t - T0 - n * P; near_ = np.abs(ph) < D_ / 2 + LOC / 24
        ks = np.unique(n[near_]); good = []
        for k in ks:
            tau = ph[(n == k) & near_]; rng = D_ / 2 + 1.5 / 24
            if (np.abs(tau) < D_ / 2).sum() < 0.6 * D_ / step or (np.abs(tau) < rng).sum() < 0.65 * 2 * rng / step or (tau < -D_ / 2 - .02).sum() < 0.25 * LOC / 24 / step or (tau > D_ / 2 + .02).sum() < 0.25 * LOC / 24 / step:
                continue
            good.append(k)
        if not good:
            return []
        z = self.z
        if inject is not None:
            m0 = np.zeros(len(t)); g = np.isin(n, good) & near_; m0[g] = shp(ph[g] - inject, shape)
            q = gp_solve(*self.F, m0[:, None])[:, 0]; q = q - self.KA @ (self.Gi @ (self.Au.T @ q)); z = z - delta * q
        out = []; J = len(self.F[0][0]); wid = D_ / 2 + e / 2 + abs(sd).max() + 0.01
        for k in good:
            tc = T0 + k * P; i0, i1 = np.searchsorted(t, [tc - wid - 0.25, tc + wid + 0.25]); tl = t[i0:i1] - tc; M = np.empty((i1 - i0, len(sd)))
            for a, s in enumerate(sd):
                M[:, a] = shp(tl - s, shape)
            # m^T Q m needs the solve on the whole series; the kernel is short enough for a local solve with a wide margin
            F = self.F; U, W, Ph, d = F
            if inject is None or True:
                zz = M.T @ z[i0:i1]
            mm = self.quad(i0, i1, M)
            q = -delta * zz - 0.5 * delta**2 * mm; b = np.argmax(q); j = np.arange(i0, i1); rr = (z[j] - (delta * 0)) ; dv = np.exp(self.theta[0]) * self.S.e[self.use][j]
            out.append((int(k), tc, q, float(np.mean((rr * dv)**2)), len(j)))
        return out

    def quad(self, i0, i1, M):
        """diagonal of M^T Q M for templates that live on rows i0:i1"""
        L = max(0, i0 - 400); H = min(len(self.tu), i1 + 400); Y = np.zeros((H - L, M.shape[1])); Y[i0 - L:i1 - L] = M; U, W, Ph, d = self.F
        x = self.theta; tt = self.tu[L:H]; key = (L, H)
        if not hasattr(self, 'cache'):
            self.cache = {}
        if key not in self.cache:
            self.cache[key] = gp_factor(tt, (np.exp(x[0]) * self.S.e[self.use][L:H])**2, *self.terms(x))
        Z = gp_solve(*self.cache[key], Y); a = (Y * Z).sum(0); B = self.KA[i0:i1].T @ M; return a - (B * (self.Gi @ B)).sum(0)


# ---------------------------------------------------------------- statistics
def per_sector(ev, sh=SH):
    """sum of the dip curves of one sector"""
    return None if not ev else np.sum([e[2] for e in ev], 0)


def summary(L, sh=SH):
    """best shift, mean and rms of the normalised likelihood"""
    L = L - L.max(); p = np.exp(L); p /= p.sum(); m = (p * sh).sum(); return sh[np.argmax(L)], m, np.sqrt((p * (sh - m)**2).sum())


@nb.njit(fastmath=True)
def best_line(Ls, ts, sh0, dsh, nsh, a_grid, b_grid):
    """max over (a, b) of sum_s L_s(a + b ts), linear interpolation; ts scaled to -1..1. Outside the shift range: the floor of the curve"""
    best = -1e300; ba = 0.; bb = 0.
    for ia in range(len(a_grid)):
        for ib in range(len(b_grid)):
            s = 0.
            for k in range(len(ts)):
                x = (a_grid[ia] + b_grid[ib] * ts[k] - sh0) / dsh
                if x < 0:
                    x = 0.
                if x > nsh - 1.001:
                    x = nsh - 1.001
                j = int(x); f = x - j; s += Ls[k, j] * (1 - f) + Ls[k, j + 1] * f
            if s > best:
                best = s; ba = a_grid[ia]; bb = b_grid[ib]
    return best, ba, bb


AG = np.arange(-100., 100.1, 2.0); BG = np.arange(-100., 100.1, 4.0)


def tstat(Ls, ts, sh=SH):
    """2 [ sum of the best values per sector - best strictly regular clock ]"""
    Ls = np.asarray(Ls); ts = np.asarray(ts, float); lo, hi = ts.min(), ts.max(); x = (ts - (lo + hi) / 2) / max((hi - lo) / 2, 1e-9)
    b, a0, b0 = best_line(Ls, x, sh[0], sh[1] - sh[0], len(sh), AG, BG)
    b2, a1, b1 = best_line(Ls, x, sh[0], sh[1] - sh[0], len(sh), a0 + np.arange(-2, 2.01, 0.5), b0 + np.arange(-4, 4.01, 1.0))
    if b2 > b:
        b, a0, b0 = b2, a1, b1
    return 2 * (Ls.max(1).sum() - b), a0, b0, x
