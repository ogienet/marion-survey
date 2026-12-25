# Systems 2 and 3: the wave expected from two bodies pulling on each other, fitted to the dip curves; amplitude, limit, and the same for injected regular clocks.
from physics import *


def ana(k, route, ft='opt', tag='', seed=2):
    res = pickle.load(open(OUT + 'res_%d_%s_%s%s.pkl' % (k, route, ft, tag), 'rb')); Q = psup(k); R = {p: np.sqrt(SYS[k]['pl'][p][3] * 1e-6) * SYS[k]['R'] * 109.076 for p in 'bc'}; m = {p: rocky(R[p]) for p in R}; V, W = lxw(k, m['b'], m['c']); print('=== %s route %s: wave period %.1f d; radii %.2f %.2f, rocky masses %.1f %.1f -> b %+.1f sin L, c %+.1f sin L min' % (SYS[k]['name'], route, Q, R['b'], R['c'], m['b'], m['c'], V.real, W.real))
    for p, pred, per in (('b', V.real, V.real / m['c']), ('c', W.real, W.real / m['b'])):
        w = Wave(res, p); X = w.sample(n=9000, seed=seed); A = np.hypot(X[:, 2], X[:, 3]); F = w.sample(n=9000, seed=seed + 1, fixed=True); s = F[:, 2] * np.sign(pred)
        l0 = max(w.lnl(a, b, 0, 0) for a in np.arange(-20, 21, 1.) for b in np.arange(-30, 31, 2.)); lm = max(w.lnl(*x) for x in X[::20])
        print('   %s (%d dips): free phase: amplitude %.1f min, 95%% below %.1f; wave against none: 2 dlnL = %.1f for 2 more numbers | phase of zero free eccentricity: %+.1f +- %.1f min (expected %.1f), 95%% below %.1f -> mass of the other planet below %.0f Earth (e = 0)' % (p, len(w.t), np.median(A), np.percentile(A, 95), 2 * (lm - l0), s.mean(), s.std(), abs(pred), np.percentile(s, 95), np.percentile(s, 95) / abs(per)), flush=True)


if __name__ == '__main__':
    for k in (2, 3):
        for r in 'BA':
            ana(k, r)
