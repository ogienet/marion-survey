# Would the gravity model fit just any set of irregular shifts?  The grid of models is compared with scrambled versions of the measured shifts.
from direct import *


def test(tag, gtag, n=4000, seed=1):
    res = pickle.load(open(OUT + 'res_%s.pkl' % tag, 'rb')); D = Data(res); z = np.load(OUT + 'gridshifts_%s.npz' % gtag); S = z['S']; ok = np.isfinite(S).all(1); S = S[ok]; P = z['p'][:len(ok)][ok]; nb_ = len(D.g['b'][0]); m = np.concatenate([D.g[p][0] for p in 'bc']); e = np.concatenate([D.g[p][1] for p in 'bc']); t = np.concatenate([D.g[p][2] for p in 'bc'])
    e2 = np.hypot(e, 2.5)          # softened errors: the grid is coarser than the valleys of the solutions
    f = lambda a, b: chi_grid(S, a, b, t, nb_).min()

    def line(a, b):
        c = 0.
        for i, j in ((0, nb_), (nb_, len(a))):
            x = (t[i:j] - t[i:j].mean()) / 1000; A = np.c_[np.ones(j - i), x]; k = np.linalg.lstsq(A / b[i:j, None], a[i:j] / b[i:j], rcond=None)[0]; c += (((a[i:j] - A @ k) / b[i:j])**2).sum()
        return c
    r0 = f(m, e2); l0 = line(m, e2); i = np.argmin(chi_grid(S, m, e2, t, nb_)); print(tag, 'models', len(S), '| measured: best grid chi2 %.1f of %.1f for straight lines; best grid point mb %.1f mc %.1f Z %+.4f %+.4f' % (r0, l0, np.exp(P[i, 0]), np.exp(P[i, 1]), P[i, 2], P[i, 3])); rng = np.random.default_rng(seed); out = {'sectors shuffled, both planets together': [], 'each planet shuffled by itself': [], 'sign of c flipped, sectors shuffled': []}
    f_ = m.copy(); f_[nb_:] *= -1; print('    sign of c flipped, sectors in place: best %.1f of %.1f' % (f(f_, e2), line(f_, e2)))
    for _ in range(n):
        p = rng.permutation(nb_); q = rng.permutation(nb_); a = np.r_[m[:nb_][p], m[nb_:][p]]; b = np.r_[e2[:nb_][p], e2[nb_:][p]]; out['sectors shuffled, both planets together'].append((f(a, b), line(a, b)))
        if _ % 4 == 0:
            a = np.r_[m[:nb_][p], m[nb_:][q]]; b = np.r_[e2[:nb_][p], e2[nb_:][q]]; out['each planet shuffled by itself'].append((f(a, b), line(a, b))); a = np.r_[m[:nb_][p], -m[nb_:][p]]; b = np.r_[e2[:nb_][p], e2[nb_:][p]]; out['sign of c flipped, sectors shuffled'].append((f(a, b), line(a, b)))
    for k, v in out.items():
        v = np.array(v); print('    %s: N=%d best grid chi2 median %.1f, 5%% %.1f, 1%% %.1f, min %.1f; as good as measured: %d; as large a fraction of the irregularity explained: %d' % (k, len(v), np.median(v[:, 0]), *np.percentile(v[:, 0], [5, 1]), v[:, 0].min(), (v[:, 0] <= r0).sum(), (1 - v[:, 0] / v[:, 1] >= 1 - r0 / l0).sum()), flush=True)


if __name__ == '__main__':
    test('1_B_opt', 'sys1', n=1200)
