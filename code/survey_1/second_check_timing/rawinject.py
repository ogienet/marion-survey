# End-to-end check: strictly regular dips are put into the raw aperture light BEFORE cleaning, flare removal and detrending (system 1),
# handled exactly like the real ones, and measured.  The errors and the test statistic must behave like in the faster injections.
from analyse import *
import det

_Z = {}


def load_inj(k, ft, inj, stray=True):
    """copy of det.load_real with dips (P, T0, D, depth fraction) subtracted from the raw light first and protected like the real ones"""
    S0 = SYS[k]; f = OUT + 'phot_%d.npz' % S0['tic']
    if f not in _Z:
        z = np.load(f, allow_pickle=True); _Z[f] = {n: z[n] for n in z.files}
    z = _Z[f]; out = []; P, T0, Du, dl = inj
    for s in S0['secs']:
        S = Sec(); S.s = s; g = lambda n: z['s%d_%s' % (s, n)]
        S.t = g('t').astype(float); S.exp = float(g('i_exp')) / 86400.; q = g('q'); sh = Shape(P, Du, S0['R'], S0['M'], dl * 1e6, S.exp); S.y = g(ft).astype(float) - dl * shp(phase(S.t, P, T0), sh)
        S.sky, S.jx, S.jy = g('sky').astype(float), g('jx').astype(float), g('jy').astype(float)
        prot = near(S.t, S0['pl'], 0.75, S.exp) | near(S.t, dict(x=(P, T0, Du, 0)), 0.75, S.exp); ok = np.ones(len(S.t), bool)
        if stray:
            ok &= (q & (2048 | 16384)) == 0
        b = S.sky; lo = np.percentile(b, 10); mb = np.median(b); ok &= b < mb + max(5 * (mb - lo), 0.7 * abs(mb)); ok &= np.isfinite(S.y)
        for _ in range(2):
            t, y = S.t[ok], S.y[ok]; r = y - rmed(t, y, 0.35); sg = mad(np.diff(r)) / np.sqrt(2); r3 = pd.Series(r).rolling(3, center=True, min_periods=1).median().values; p = prot[ok]
            bad = (r > 4.5 * sg) | ((r < -4.5 * sg) & ~p) | ((r < -6.5 * sg) & p); fl = r3 > 3.0 * sg; fl |= np.r_[False, fl[:-1]] | np.r_[False, False, fl[:-2]] | np.r_[fl[1:], False]; bad |= fl; i = np.where(ok)[0]; ok[i[bad]] = False
        t, y = S.t[ok], S.y[ok]; d = np.abs(np.diff(y, prepend=y[0])); blk = np.floor((t - t[0]) / 0.25).astype(int); qn = pd.Series(d).groupby(blk).transform('median').values; i = np.where(ok)[0]; ok[i[qn > 1.8 * np.median(d)]] = False
        for a in ('t', 'y', 'sky', 'jx', 'jy'):
            setattr(S, a, getattr(S, a)[ok])
        S.e = np.ones(len(S.t)); out.append(S)
    return out


def go(p, dl, N, seed, bt, tmax):
    k = 1; P, T0, Du, _ = SYS[k]['pl'][p]; rng = np.random.default_rng(seed); t0 = time.time(); L, nd = [], []
    while len(L) < N and time.time() - t0 < tmax:
        P1 = P * (1 + rng.uniform(-.015, .015)); T1 = T0 + rng.uniform(0, P1); pl = dict(SYS[k]['pl']); pl['x'] = (P1, T1, Du, 0); row = np.full((8, len(SH)), np.nan); n = np.zeros(8, int)
        for j, S in enumerate(load_inj(k, 'opt', (P1, T1, Du, dl))):
            R = RouteA(S, pl, kn=0.6, freqs=CONF[k]['freqs']); real_ = near(S.t, SYS[k]['pl'], PADM, S.exp); ev = [e for e in R.dips(P1, T1, Du, Shape(P, Du, SYS[k]['R'], SYS[k]['M'], SYS[k]['pl'][p][3], S.exp), dl, valid=R.keep & ~real_) if e[3] < QMAX]; n[j] = len(ev)
            if ev:
                row[j] = per_sector(ev) / bt[j]; row[j] -= row[j].max()
        L.append(row); nd.append(n)
    L, nd = np.array(L), np.array(nd); z = []; T = []; tm = res['tmid']
    for i in range(len(L)):
        g = nd[i] > 0
        for j in np.where(g)[0]:
            b, m, sd = summary(L[i, j]); z.append((m / sd, m, sd))
        if g.sum() >= 7:
            T.append(tstat(L[i][g], tm[g])[0])
    z = np.array(z); T = np.array(T); real_T = tests(res, p)[0]; print('planet %s: %d end-to-end regular clocks (%.0f s): |shift/error| at 68%%: %.2f, mean shift %+.2f min; T1 median %.1f, 95%% %.1f, max %.1f (N=%d); real dips %.1f' % (p, len(L), time.time() - t0, np.percentile(np.abs(z[:, 0]), 68.3), np.median(z[:, 1]), np.median(T), np.percentile(T, 95), T.max(), len(T), real_T), flush=True)


if __name__ == '__main__':
    res = pickle.load(open(OUT + 'res_1_A_opt_big.pkl', 'rb'))
    go('b', res['dep']['b'] * 1e-6, 400, 21, res['b']['bt'], 100); go('c', res['dep']['c'] * 1e-6, 400, 22, res['c']['bt'], 100)
