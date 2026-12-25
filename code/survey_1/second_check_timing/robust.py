# Attempts to break a claim of irregular dips, from the saved result files: jackknife over sectors and dips, sector scrambles, combined test.
from analyse import *


def stat(Ls, ts):
    return tstat(Ls, ts)[0]


def scramble(res, p, N=20000, seed=5, use=None):
    """null distribution with independent sectors: for every sector a randomly chosen injected regular clock.  Same sectors as in the real data"""
    rng = np.random.default_rng(seed); nl = res['null'][p]; g = np.where(res[p]['n'] > 0)[0] if use is None else np.array(use); tm = res['tmid'][g]; pool = [nl['L'][nl['nd'][:, j] > 0, j].astype(float) for j in g]
    return np.array([stat(np.array([q[rng.integers(len(q))] for q in pool]), tm) for _ in range(N)])


def pval(T, Tn):
    return (np.sum(Tn >= T) + 1) / (len(Tn) + 1)


def jack_sectors(res, p, Ns=3000):
    n = res[p]['n']; g = np.where(n > 0)[0]; ts = sector_times(res, p); out = []
    for d in g:
        u = np.array([j for j in g if j != d]); T = stat(res[p]['L'][u], ts[u]); Tn = scramble(res, p, Ns, seed=7, use=u); out.append((res['secs'][d], T, np.percentile(Tn, 99), Tn.max(), (Tn >= T).sum(), Ns))
    return out


def jack_dips(res, p):
    """T1 after leaving out one dip at a time"""
    ts = sector_times(res, p); out = []
    for j, s in enumerate(res['secs']):
        ev = res['ev'][p][s]
        for i in range(len(ev)):
            L = res[p]['L'].copy(); rest = [e for m, e in enumerate(ev) if m != i]
            if rest:
                x = per_sector([(0, 0, e[2] / res[p]['bt'][j]) for e in rest]); L[j] = x - x.max()
            use = [q for q in np.where(res[p]['n'] > 0)[0] if q != j or rest]; out.append((s, ev[i][1], stat(L[use], ts[use])))
    return out


def anti(res, N=20000, seed=3):
    """are the shifts of the two planets opposite?  correlation of the sector shifts after removing each planet's best line, against scrambled regular clocks"""
    def get(L):
        return np.array([summary(q)[1:] for q in L])
    a, b = get(res['b']['L']), get(res['c']['L']); g = (res['b']['n'] > 0) & (res['c']['n'] > 0); t = res['tmid'][g]; x = (t - t.mean()) / 1000

    def cor(m1, e1, m2, e2):
        A = np.c_[np.ones(len(x)), x]; r1 = m1 - A @ np.linalg.lstsq(A / e1[:, None], m1 / e1, rcond=None)[0]; r2 = m2 - A @ np.linalg.lstsq(A / e2[:, None], m2 / e2, rcond=None)[0]; w = 1 / (e1 * e2); return (w * r1 * r2).sum() / np.sqrt(((r1 / e1)**2).sum() * ((r2 / e2)**2).sum()), (r1 * r2 / e1 / e2).sum()
    r, s = cor(a[g, 0], a[g, 1], b[g, 0], b[g, 1]); rng = np.random.default_rng(seed); J = np.where(g)[0]; P = {}
    for p in 'bc':
        nl = res['null'][p]; P[p] = [np.array([summary(q)[1:] for q in nl['L'][nl['nd'][:, j] > 0, j][:400]]) for j in J]
    out = []
    for _ in range(N):
        u = np.array([q[rng.integers(len(q))] for q in P['b']]); v = np.array([q[rng.integers(len(q))] for q in P['c']]); out.append(cor(u[:, 0], u[:, 1], v[:, 0], v[:, 1]))
    out = np.array(out); return r, s, out
