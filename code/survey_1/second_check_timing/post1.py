# Posterior for system 1 with walkers started in both good solutions; usage: run(tag, se, name, tmax)
from direct import *
SEEDS = ([np.log(2.21), np.log(5.69), -.0083, .0080], [np.log(2.58), np.log(8.37), -.0104, .0097])


def modes(M, se, seeds=SEEDS):
    out = []
    for p in seeds:
        x = M.from_matched(full4(np.array(p))); c, x1, s = M.lm(x, se=se, nfev=40); c, x1, s = M.lm(x1, se=se, nfev=25); H = s.jac.T @ s.jac; out.append((c, x1, np.linalg.inv(H)))
    return out


def run(tag, se, name, tmax=230, nw=36, drop=(), full=None, seeds=SEEDS, resume=True, k=None):
    res = pickle.load(open(OUT + 'res_%s.pkl' % tag, 'rb')); D = Data(res, drop=drop)
    if full is not None:
        D.tmin, D.tmax, D.tref = full.tmin, full.tmax, full.tref
    M = Direct(D); f = OUT + 'direct_%s.npz' % name
    if not (resume and os.path.exists(f)):
        md = modes(M, se, seeds); rng = np.random.default_rng(3)
        for c, x, Cv in md:
            print('  mode chi2 %.1f mb %.2f mc %.2f (+-%.0f%%, %.0f%%) Z %+.4f %+.4f' % (c, *np.exp(x[:2]), *(100 * np.sqrt(np.diag(Cv))[:2]), *zw(x)[:2]), flush=True)
        X, L, C = [], [], []; i = 0
        while len(X) < nw:
            c, x, Cv = md[0] if len(X) < 2 * nw // 3 else md[-1]; y = x + 0.5 * np.linalg.cholesky(Cv + 1e-14 * np.diag(np.diag(Cv))) @ rng.normal(size=10); c = (M.res(y)**2).sum(); i += 1
            if c < 200 and (np.abs(y[2:6]) < .3).all():
                X.append(y); L.append(-0.5 * c - 0.5 * (y[2:6]**2).sum() / se**2 + y[0] + y[1]); C.append(c)
        p = rng.permutation(nw); np.savez(f, X=np.array([np.array(X)[p]]), L=np.array([np.array(L)[p]]), C=np.array([np.array(C)[p]]))
    X, L, C = sample(M, None, se, name, tmax=tmax, nw=nw, seed=int(time.time()) % 1000); post(X, L, C, label=name); return M, X, L, C
