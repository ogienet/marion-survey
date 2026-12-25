# Leave one sector out: the gravity models are weighted by how well they fit the OTHER sectors and then predict the shifts of the missing one.
# Two ways: (1) the whole grid of models (global, coarse, errors softened by 2.5 min), (2) sampling around the solutions with the direct fit.
from post1 import *


def grid_loo(tag='1_B_opt_v2', gtag='sys1', soft=2.5):
    res = pickle.load(open(OUT + 'res_%s.pkl' % tag, 'rb')); D = Data(res); z = np.load(OUT + 'gridshifts_%s.npz' % gtag); S = z['S']; ok = np.isfinite(S).all(1); S = S[ok]; nb_ = len(D.g['b'][0]); secs = D.g['b'][3]; tot = 0; tot0 = 0; n = 0
    print('grid of %d models, errors softened by %.1f min' % (len(S), soft)); print(' missing   b: predicted      measured     strict clock | c: predicted      measured     strict clock')
    for s in secs:
        pr = {}; c2 = np.zeros(len(S)); ln = {}
        for p, a, b in (('b', 0, nb_), ('c', nb_, 2 * nb_)):
            m, e, t, ss = D.g[p]; k = ss != s; e2 = np.hypot(e, soft); x = (t - t[k].mean()) / 1000; A = np.c_[np.ones(k.sum()), x[k]]; H = np.linalg.solve((A / e2[k, None]).T @ (A / e2[k, None]), (A / e2[k, None]).T / e2[k]); d = m[k] - S[:, a:b][:, k]; co = d @ H.T; r = (d - co @ A.T) / e2[k]; c2 += (r**2).sum(1); j = np.where(~k)[0][0]; pr[p] = S[:, a + j] + co[:, 0] + co[:, 1] * x[j]; c0 = H @ m[k]; ln[p] = c0[0] + c0[1] * x[j]
        w = np.exp(-0.5 * (c2 - c2.min())); w /= w.sum(); o = []
        for p in 'bc':
            m, e, t, ss = D.g[p]; j = np.where(ss == s)[0][0]; mu = (w * pr[p]).sum(); sd = np.sqrt((w * (pr[p] - mu)**2).sum()); q = (m[j] - mu) / np.hypot(sd, e[j]); tot += q * q; n += 1; tot0 += ((m[j] - ln[p]) / e[j])**2; o.append('%+6.1f+-%4.1f  %+6.1f+-%4.1f  %+6.1f' % (mu, sd, m[j], e[j], ln[p]))
        print('   S%-4d  ' % s + ' | '.join(o) + '   (effective models %.0f, best chi2 of the rest %.1f)' % (1 / (w**2).sum(), c2.min()))
    print('sum of squared normalised misses: %.1f for %d predictions (strict clock: %.1f)' % (tot, n, tot0), flush=True)


def direct_loo(s, tag='1_B_opt_v2', se=0.02, tmax=70):
    res = pickle.load(open(OUT + 'res_%s.pkl' % tag, 'rb')); full = Data(res); M, X, L, C = run(tag, se, 'loo_S%d' % s, tmax=tmax, drop=(s,), full=full, resume=False, nw=30); k = len(X) // 2; Y = X[k:].reshape(-1, 10); rng = np.random.default_rng(0); Y = Y[rng.choice(len(Y), 250, replace=False)]; P = {'b': [], 'c': []}
    for y in Y:
        a, b = M.times(y)
        for p, t in (('b', a), ('c', b)):
            j = list(full.g[p][3]).index(s); P[p].append(full.sector_mean(full.shifts(t, p), p)[j])
    o = []
    for p in 'bc':
        j = list(full.g[p][3]).index(s); v = np.array(P[p]); v = v[np.isfinite(v)]; o.append('%s predicted %+.1f (%+.1f to %+.1f) measured %+.1f+-%.1f' % (p, np.median(v), *np.percentile(v, [15.9, 84.1]), full.g[p][0][j], full.g[p][1][j]))
    print('S%d left out, direct sampling: ' % s + ' | '.join(o), flush=True)


if __name__ == '__main__':
    grid_loo()
