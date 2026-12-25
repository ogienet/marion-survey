# Direct gravity fit: the ten numbers (two masses, two eccentricity vectors, two osculating periods and transit times at the middle of the data)
# go straight into the integration and the calculated times are compared with the measured ones.  No matching, no extra lines.
from search4 import *


class Direct:
    def __init__(self, D, dt=0.3):
        self.D = D; self.dt = dt; (Pb, Tb, _, _), (Pc, Tc, _, _) = D.pl['b'], D.pl['c']; self.Tb0 = Tb + np.round((D.tref - Tb) / Pb) * Pb; self.Tc0 = Tc + np.round((D.tref - Tc) / Pc) * Pc; self.Pb, self.Pc = Pb, Pc
        self.m = np.concatenate([D.g[p][0] for p in 'bc']); self.e = np.concatenate([D.g[p][1] for p in 'bc'])

    # x = ln mb, ln mc, kb, hb, kc, hc, then P and T offsets in units of 1e-3 d
    def times(self, x):
        D = self.D; return transits_wh(D.M, np.exp(x[0]) * ME, np.exp(x[1]) * ME, self.Pb + x[6] * 1e-3, self.Tb0 + x[7] * 1e-3, x[2], x[3], self.Pc + x[8] * 1e-3, self.Tc0 + x[9] * 1e-3, x[4], x[5], D.tref, D.tmin, D.tmax, self.dt)

    def model(self, x):
        D = self.D
        try:
            a, b = self.times(x)
        except Exception:
            return None
        s = np.concatenate([D.sector_mean(D.shifts(t, p), p) for p, t in (('b', a), ('c', b))]); return s if np.isfinite(s).all() else None

    def res(self, x):
        s = self.model(x); return np.full(len(self.m), 60.) if s is None else (self.m - s) / self.e

    def from_matched(self, q):
        a, b, st = ttv_model(self.D, q, it=8); return np.r_[np.log(q[:2]), q[2:], (st[0] - self.Pb) * 1e3, (st[1] - self.Tb0) * 1e3, (st[2] - self.Pc) * 1e3, (st[3] - self.Tc0) * 1e3]

    def lm(self, x0, se=0.03, nfev=30, fixW=False):
        sc = np.r_[.1, .1, .001, .001, .001, .001, .1, 1., .1, 1.]

        def f(x):
            return np.r_[self.res(np.r_[np.clip(x[:2], -4, 5), x[2:]]), x[2:6] / se]
        s = least_squares(f, x0, x_scale=sc, diff_step=None, jac=lambda x: self.jac(f, x, sc), max_nfev=nfev); r = self.res(s.x); return (r**2).sum(), s.x, s

    @staticmethod
    def jac(f, x, sc):
        J = []
        for i in range(len(x)):
            h = sc[i] * 0.02; y = x.copy(); y[i] += h; z = x.copy(); z[i] -= h; J.append((f(y) - f(z)) / 2 / h)
        return np.array(J).T


def zw(x):
    return (F_ * x[2] + G_ * x[4]) / N_, (F_ * x[3] + G_ * x[5]) / N_, (G_ * x[2] - F_ * x[4]) / N_, (G_ * x[3] - F_ * x[5]) / N_


def sample(M, x0, se, tag, tmax=250, nw=32, seed=1, C0=None, resume=True):
    """affine invariant ensemble (stretch + differential evolution moves); flat prior in mass, Gaussian se per eccentricity component"""
    f = OUT + 'direct_%s.npz' % tag; rng = np.random.default_rng(seed + int(time.time()) % 99991); t0 = time.time(); nd = 10

    def lp(x):
        if not (-3.5 < x[0] < 4.2 and -3.5 < x[1] < 4.2) or np.abs(x[2:6]).max() > .3:
            return -np.inf, 1e9
        c = (M.res(x)**2).sum(); return -0.5 * c - 0.5 * (x[2:6]**2).sum() / se**2 + x[0] + x[1], c
    if resume and os.path.exists(f):
        z = np.load(f); hX, hL, hC = list(z['X']), list(z['L']), list(z['C']); X, L, C = hX[-1].copy(), hL[-1].copy(), hC[-1].copy()
    else:
        if C0 is None:
            _, x0, s = M.lm(x0, se); H = s.jac.T @ s.jac; C0 = np.linalg.inv(H + 1e-9 * np.diag(np.diag(H)))
        A = np.linalg.cholesky(C0 + 1e-14 * np.diag(np.diag(C0))); X, L, C = [], [], []
        while len(X) < nw:
            y = x0 + 0.6 * A @ rng.normal(size=nd); l, c = lp(y)
            if np.isfinite(l) and c < 200:
                X.append(y); L.append(l); C.append(c)
        X, L, C = np.array(X), np.array(L), np.array(C); hX, hL, hC = [], [], []
    n = len(X); acc = tot = 0; a = 2.0
    while time.time() - t0 < tmax:
        for half in (0, 1):
            I = np.arange(n)[half::2]; J = np.arange(n)[1 - half::2]
            for i in I:
                j, j2 = rng.choice(J, 2, replace=False)
                if rng.random() < 0.5:
                    zz = ((a - 1) * rng.random() + 1)**2 / a; y = X[j] + zz * (X[i] - X[j]); lz = (nd - 1) * np.log(zz)
                else:
                    y = X[i] + (2.38 / np.sqrt(2 * nd) if rng.random() < .85 else 1.0) * (X[j] - X[j2]); lz = 0.
                l, c = lp(y); tot += 1
                if np.log(rng.random()) < lz + l - L[i]:
                    X[i], L[i], C[i] = y, l, c; acc += 1
        hX.append(X.copy()); hL.append(L.copy()); hC.append(C.copy())
    np.savez(f, X=np.array(hX), L=np.array(hL), C=np.array(hC)); print('direct %s: %d steps x %d walkers, acceptance %.2f' % (tag, len(hX), n, acc / max(1, tot)), flush=True); return np.array(hX), np.array(hL), np.array(hC)


def post(X, L, C, burn=0.4, label=''):
    k = int(len(X) * burn); Y = X[k:].reshape(-1, X.shape[2]); c = C[k:].ravel(); mb, mc = np.exp(Y[:, 0]), np.exp(Y[:, 1]); pc = lambda v: tuple(np.percentile(v, [50, 84.13, 15.87])); q = lambda v, d=2: ('%%.%df (+%%.%df -%%.%df)' % (d, d, d)) % (pc(v)[0], pc(v)[1] - pc(v)[0], pc(v)[0] - pc(v)[2]); Z = zw(Y.T)
    # split-chain check
    n = len(X) - k; h1, h2 = X[k:k + n // 2, :, :2], X[k + n // 2:, :, :2]; d = np.abs(np.median(h1, (0, 1)) - np.median(h2, (0, 1))) / X[k:, :, :2].reshape(-1, 2).std(0)
    print(label, 'mb', q(mb), 'mc', q(mc), 'ratio', q(mb / mc), '| 95%% mb %.2f-%.2f mc %.2f-%.2f' % (*np.percentile(mb, [2.5, 97.5]), *np.percentile(mc, [2.5, 97.5])), '| chi2 best %.1f median %.1f' % (C.min(), np.median(c)), '| Zk %s Zh %s' % (q(Z[0], 4), q(Z[1], 4)), '| eb %s ec %s' % (q(np.hypot(Y[:, 2], Y[:, 3]), 3), q(np.hypot(Y[:, 4], Y[:, 5]), 3)), '| halves differ by %.2f %.2f sd' % tuple(d), flush=True)


def grid_shifts(D, tag, pts, it=4, dt=0.35, tmax=270):
    """model shifts (all sectors, both planets) on a list of (ln mb, ln mc, Zk, Zh); resumable.  Independent of the measured values"""
    f = OUT + 'gridshifts_%s.npz' % tag; t0 = time.time(); S = []
    if os.path.exists(f):
        S = list(np.load(f)['S'])
    k = len(S); nv = sum(len(D.g[p][0]) for p in 'bc')
    while k < len(pts) and time.time() - t0 < tmax:
        try:
            a, b, st = ttv_model(D, full4(pts[k]), it=it, dt=dt); s = np.concatenate([D.sector_mean(D.shifts(t, p), p) for p, t in (('b', a), ('c', b))])
        except Exception:
            s = np.full(nv, np.nan)
        S.append(s); k += 1
    np.savez(f, S=np.array(S), p=pts[:len(S)], n=len(pts)); print('grid %s: %d of %d' % (tag, len(S), len(pts)), flush=True); return np.array(S), pts[:len(S)]


def chi_grid(S, m, e, t, nb_):
    """chi2 of every grid model after the best straight line per planet"""
    c = 0.
    for a, b in ((0, nb_), (nb_, len(m))):
        x = (t[a:b] - t[a:b].mean()) / 1000; W = 1 / e[a:b]; A = np.c_[np.ones(b - a), x] * W[:, None]; R = np.eye(b - a) - A @ np.linalg.solve(A.T @ A, A.T); c = c + ((((m[a:b] - S[:, a:b]) * W) @ R.T)**2).sum(1)
    return c


def mass_grid_points(n=20000, seed=4, lo=(0.7, 1.5), hi=(9., 14.), zmax=0.022):
    from scipy.stats import qmc
    u = qmc.Sobol(4, scramble=True, seed=seed).random(n); r = zmax * np.sqrt(u[:, 2]); a = 2 * np.pi * u[:, 3]
    return np.c_[np.log(lo[0]) + u[:, 0] * np.log(hi[0] / lo[0]), np.log(lo[1]) + u[:, 1] * np.log(hi[1] / lo[1]), r * np.cos(a), r * np.sin(a)]
