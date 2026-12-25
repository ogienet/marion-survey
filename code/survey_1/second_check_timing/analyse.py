# One complete timing analysis of a system: real dips, injected regular dips, tempered errors, regular-clock test.  Results are pickled.
import pickle
from measure import *


def analyse(k, route='A', ft='opt', kn=0.6, N=1500, seed=101, tmax=130, waves=True, stray=True, iters=3, tag='', Rs=None, verbose=True, thetas=None, save=True, nullN=None):
    t0 = time.time(); Rs = Rs or prepare(k, route, ft, kn, waves, stray, thetas=thetas)
    ev, dep, shf = solve(k, route, Rs, iters=iters, verbose=False)
    res = dict(k=k, route=route, ft=ft, kn=kn, dep=dep, secs=np.array([R.S.s for R in Rs]), tmid=np.array([np.median(R.S.t) for R in Rs]), ev={}, null={}, theta={R.S.s: getattr(R, 'theta', None) for R in Rs})
    for i, p in enumerate('bc'):
        L, nd, secs, eph = null(k, p, route, N, seed + i, Rs=Rs, delta=dep[p], tmax=tmax)
        bt = temper(L, nd); rl = np.zeros((len(secs), len(SH))); n = np.zeros(len(secs), int)
        for j, s in enumerate(secs):
            e = ev[p][s]; n[j] = len(e)
            if e:
                x = per_sector(e) / bt[j]; rl[j] = x - x.max()
        res['ev'][p] = {s: [(a[0], a[1], a[2] - a[2].max(), a[3], a[4]) for a in ev[p][s]] for s in ev[p]}
        res['null'][p] = dict(L=(L / bt[None, :, None]).astype(np.float32), nd=nd, bt=bt, eph=eph); res[p] = dict(L=rl, n=n, bt=bt)
    if route == 'B':                                    # leave the objects with the real data in
        pass
    res['time'] = time.time() - t0
    if save:
        pickle.dump(res, open(OUT + 'res_%d_%s_%s%s.pkl' % (k, route, ft, tag), 'wb'))
    if verbose:
        show(res)
    return res


def sector_times(res, p):
    """epoch of each sector's measurement: mean time of the dips used"""
    return np.array([np.mean([e[1] for e in res['ev'][p][s]]) if res['ev'][p][s] else np.nan for s in res['secs']])


def tests(res, p, minsec=None):
    n = res[p]['n']; g = n > 0; ts = sector_times(res, p); T, a, b, x = tstat(res[p]['L'][g], ts[g]); nl = res['null'][p]; need = g.sum() if minsec is None else minsec; Tn = []
    tm = res['tmid']
    for i in range(len(nl['L'])):
        q = (nl['nd'][i] > 0) & g
        if q.sum() >= need - 1:
            Tn.append((tstat(nl['L'][i][q], tm[q])[0], q.sum(), i))
    return T, a, b, np.array(Tn)


def show(res):
    k, route, ft = res['k'], res['route'], res['ft']
    print('=== %s, route %s, flux %s, kn %.2f  (%.0f s)' % (SYS[k]['name'], route, ft, res['kn'], res['time']))
    for p in 'bc':
        T, a, b, Tn = tests(res, p); nl = res['null'][p]; i0 = np.argmin(np.abs(SH)); z = []
        for j in range(len(res['secs'])):
            q = nl['nd'][:, j] > 0; x = nl['L'][q, j]; pr = np.exp(x - x.max(1)[:, None]); pr /= pr.sum(1)[:, None]; m = pr @ SH; sd = np.sqrt((pr * (SH[None] - m[:, None])**2).sum(1)); z.append(np.percentile(np.abs(m / sd), 68.3))
        print(' planet %s depth %.0f ppm (given %.0f) | ' % (p, res['dep'][p], SYS[k]['pl'][p][3]) + '  '.join('S%d(%d) %+.1f+-%.1f' % ((s, res[p]['n'][j]) + tuple(summary(res[p]['L'][j])[1:])) for j, s in enumerate(res['secs']) if res[p]['n'][j]))
        print('    errors: temper %s, injected |z| at 68%% %.2f (range %.2f-%.2f)' % (np.round(nl['bt'], 2), np.mean(z), min(z), max(z)))
        print('    regular-clock test: T1 = %.1f; injected regular clocks N = %d: median %.1f, 95%% %.1f, 99%% %.1f, max %.1f; at or above the real one: %d' % (T, len(Tn), np.median(Tn[:, 0]), np.percentile(Tn[:, 0], 95), np.percentile(Tn[:, 0], 99), Tn[:, 0].max(), (Tn[:, 0] >= T).sum()), flush=True)
