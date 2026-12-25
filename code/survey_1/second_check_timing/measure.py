# Real dips: iterate the two planets (each measured with the other one's dips taken out), depth fitted, errors tempered with the injected dips.
from drive import *


BTG = np.exp(np.linspace(np.log(0.7), np.log(8.0), 40))


def cred(x, b, i0):
    """credible level at which the true shift is reached, for tempered curves x/b (rows)"""
    q = x / b; q = np.exp(q - q.max(1)[:, None]); q /= q.sum(1)[:, None]; return (q * (q > q[:, i0][:, None])).sum(1) + 0.5 * q[:, i0]


def temper(L, nd, i0=None, need=1):
    """per sector factor beta^2 that makes the normalised likelihood exp(lnL/beta^2) an honest probability: the true shift of the
    injected dips must lie inside the X per cent region in X per cent of the trials (least squares on the quantiles 0.3-0.95)"""
    i0 = np.argmin(np.abs(SH)) if i0 is None else i0; b = []; qs = np.array([.3, .4, .5, .6, .683, .75, .8, .85, .9, .95])
    for j in range(L.shape[1]):
        g = nd[:, j] >= need
        if g.sum() < 50:
            b.append(np.nan); continue
        x = L[g, j].astype(float); d = [((np.quantile(cred(x, bb, i0), qs) - qs)**2).sum() for bb in BTG]; b.append(BTG[int(np.argmin(d))])
    b = np.array(b); return np.where(np.isfinite(b), b, np.nanmedian(b))


def depth_scan(k, p, route, Rs, other, ds):
    """total lnL with free shift per sector as a function of the depth"""
    out = []
    for d in ds:
        ev = real(k, p, route, Rs, d * 1e-6, other); s = 0
        for q in ev.values():
            if q:
                s += lnl_abs(q).max()
        out.append(s)
    return np.array(out)


def lnl_abs(ev):
    return np.sum([e[2] for e in ev], 0)


def solve(k, route, Rs, iters=3, fitdepth=None, verbose=True):
    fitdepth = (k < 4) if fitdepth is None else fitdepth          # the planted depths are known
    pl = SYS[k]['pl']; dep = {p: pl[p][3] for p in pl}; shf = {p: {} for p in pl}; ev = {}
    for it in range(iters):
        for p, q in (('c', 'b'), ('b', 'c')):
            oth = model_other(k, q, Rs, shf[q], dep[q] * 1e-6) if (it or p == 'b') else model_other(k, q, Rs, {}, dep[q] * 1e-6 * 0)
            if fitdepth:
                ds = pl[p][3] * np.arange(0.5, 1.61, 0.05); s = depth_scan(k, p, route, Rs, oth, ds); c = np.polyfit(ds[max(0, s.argmax() - 3):s.argmax() + 4], s[max(0, s.argmax() - 3):s.argmax() + 4], 2); dep[p] = float(-c[1] / 2 / c[0]) if c[0] < 0 else float(ds[s.argmax()])
                err = float(1 / np.sqrt(-2 * c[0])) if c[0] < 0 else np.nan
            ev[p] = real(k, p, route, Rs, dep[p] * 1e-6, oth); shf[p] = {s: summary(per_sector(e))[1] for s, e in ev[p].items() if e}
            if verbose and it == iters - 1:
                print('  planet %s: fitted depth %.0f +- %.0f (white) ppm, given %.0f' % (p, dep[p], err if fitdepth else 0, pl[p][3]))
    return ev, dep, shf
