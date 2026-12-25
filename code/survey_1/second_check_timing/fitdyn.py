# Two bodies pulling on each other: fit of the measured shifts with direct integrations.
from analyse import *
from nbody import *
from scipy.optimize import least_squares


class Data:
    """dip curves of a result file"""
    def __init__(self, res, k=None, drop=()):
        self.k = k or res['k']; self.M = SYS[self.k]['M']; self.pl = SYS[self.k]['pl']; self.secs = res['secs']; self.res = res; self.d = {}; self.g = {}
        for p in 'bc':
            P, T0, D, _ = self.pl[p]; n, C, S, m, e, t = [], [], [], [], [], []
            for j, s in enumerate(self.secs):
                if s in drop or not res['ev'][p][s]:
                    continue
                ev = res['ev'][p][s]; bt = res[p]['bt'][j]
                for q in ev:
                    n.append(int(round((q[1] - T0) / P))); C.append(q[2] / bt); S.append(s)
                L = per_sector([(0, 0, q[2] / bt) for q in ev]); a = summary(L); m.append(a[1]); e.append(max(a[2], 1.0)); t.append(np.mean([q[1] for q in ev]))
            self.d[p] = (np.array(n), np.array(C), np.array(S)); self.g[p] = (np.array(m), np.array(e), np.array(t), np.array([s for s in self.secs if s not in drop and res['ev'][p][s]]))
        self.tmin = min(self.pl[p][1] + self.d[p][0].min() * self.pl[p][0] for p in 'bc') - 8; self.tmax = max(self.pl[p][1] + self.d[p][0].max() * self.pl[p][0] for p in 'bc') + 8; self.tref = 0.5 * (self.tmin + self.tmax)

    def shifts(self, t, p):
        """minutes from the given strict clock for the epochs of the measured dips (nan if missing)"""
        P, T0 = self.pl[p][:2]; n = np.round((t - T0) / P).astype(int); o = (t - T0 - n * P) * 1440; q = np.full(len(self.d[p][0]), np.nan); i = {a: b for a, b in zip(n, o)}
        return np.array([i.get(a, np.nan) for a in self.d[p][0]])

    def sector_mean(self, s, p):
        S = self.d[p][2]; return np.array([np.mean(s[S == a]) for a in self.g[p][3]])

    def lnl(self, s, p):
        C = self.d[p][1]; x = np.clip((s - SH[0]) / (SH[1] - SH[0]), 0, len(SH) - 1.001); j = x.astype(int); f = x - j; i = np.arange(len(C)); return (C[i, j] * (1 - f) + C[i, j + 1] * f).sum()


def ttv_model(D, q, start=None, it=4, dt=0.3):
    """q = mb, mc (Earth masses), kb, hb, kc, hc.  mean periods over the data span held at the given ones"""
    (Pb, Tb, _, _), (Pc, Tc, _, _) = D.pl['b'], D.pl['c']; Tb0 = Tb + np.round((D.tref - Tb) / Pb) * Pb; Tc0 = Tc + np.round((D.tref - Tc) / Pc) * Pc
    a, b, st = matched_wh(D.M, q[0] * ME, q[1] * ME, q[2], q[3], q[4], q[5], Pb, Tb0, Pc, Tc0, D.tref, D.tmin, D.tmax, dt, it); return a, b, st


def resid(D, q, full=False):
    """residuals of the sector means after the best straight line per planet"""
    try:
        a, b, st = ttv_model(D, q)
    except Exception:
        r = np.full(sum(len(D.g[p][0]) for p in 'bc'), 50.); return (r, None) if full else r
    out = []; info = {}
    for p, t in (('b', a), ('c', b)):
        s = D.sector_mean(D.shifts(t, p), p); m, e, tt, ss = D.g[p]
        if not np.isfinite(s).all():
            r = np.full(sum(len(D.g[p][0]) for p in 'bc'), 50.); return (r, None) if full else r
        x = (tt - tt.mean()) / 1000; A = np.c_[np.ones(len(x)), x]; c = np.linalg.lstsq(A / e[:, None], (m - s) / e, rcond=None)[0]; out.append((m - s - A @ c) / e); info[p] = (s + A @ c, c)
    r = np.concatenate(out); return (r, info) if full else r


def search(D, N=600, seed=1, sm=(0.5, 12.), se=0.02, tmax=60, verbose=True):
    rng = np.random.default_rng(seed); t0 = time.time(); out = []
    for i in range(N):
        q = np.r_[np.exp(rng.uniform(np.log(sm[0]), np.log(sm[1]), 2)), rng.normal(0, se, 4)]
        if i % 6 == 0:
            q[2:] *= 0.1
        r = resid(D, q); out.append(((r**2).sum(), q))
        if time.time() - t0 > tmax:
            break
    out.sort(key=lambda z: z[0])
    if verbose:
        print('random starts', len(out), 'best chi2', [round(z[0], 1) for z in out[:10]])
    return out


def polish(D, q0, prior=None, max_nfev=25):
    """least squares from q0; prior: sigma of a Gaussian prior on each eccentricity component"""
    def f(x):
        q = np.r_[np.exp(np.clip(x[:2], -3, 4)), x[2:]]; r = resid(D, q); return np.r_[r, x[2:] / prior] if prior else r
    x0 = np.r_[np.log(q0[:2]), q0[2:]]; s = least_squares(f, x0, x_scale=np.r_[.3, .3, .01, .01, .01, .01], diff_step=np.r_[.02, .02, .02, .02, .02, .02], max_nfev=max_nfev, loss='linear'); q = np.r_[np.exp(s.x[:2]), s.x[2:]]; r = resid(D, q); return (r**2).sum(), q, s
