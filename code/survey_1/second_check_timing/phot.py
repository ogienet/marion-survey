# Pixel photometry for the timing check.  Raw cut-outs -> three apertures + a PSF flux, own sky removal, times corrected to the star.
# Output: phot_<tic>.npz with, for every sector s, arrays s<..>_t, _opt, _core, _wide, _psf, _sky, _jx, _jy, _q and scalars.
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import numpy as np, pandas as pd, sys, warnings
warnings.filterwarnings('ignore')
from scipy.ndimage import map_coordinates
sys.path.insert(0, '/home/claude/skeptic/ttv')
from barycheck import wcs_of, time_fix, RADEC, T3
CUT = '/home/claude/skeptic/tess/cut/'
AUX = '/home/claude/skeptic/tess/'
OUT = '/home/claude/skeptic/ttv/'
PM = {42515308: (-374.1, -388.8), 401854047: (-112.2, 124.5), 118391363: (-152.9, -29.5)}   # mas/yr, epoch J2016 positions
TM = {42515308: 11.2, 401854047: 13.29, 118391363: 12.25}
BAD = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 4096          # flags never used; 2048 and 16384 (stray light) are kept as an own mask
_prf = {}


def prf_at(sector, cam, ccd, row, col):
    """SPOC pixel response function (9x oversampled), interpolated to the detector position"""
    st = 's0001' if sector <= 3 else 's0004'
    f = AUX + 'prf/prf_%s_%d_%d.npz' % (st, cam, ccd)
    if not os.path.exists(f):
        f = AUX + 'prf/prf_s0001_%d_%d.npz' % (cam, ccd)
    if f not in _prf:
        z = np.load(f)
        _prf[f] = {k: z[k] for k in z.files}
    d = _prf[f]
    rs = np.array([1, 513, 1025, 1536, 2048]); cs = np.array([45, 557, 1069, 1580, 2092])
    r = np.clip(row, 1, 2048); c = np.clip(col, 45, 2092)
    i = min(3, np.searchsorted(rs, r, 'right') - 1); j = min(3, np.searchsorted(cs, c, 'right') - 1)
    u = (r - rs[i]) / (rs[i + 1] - rs[i]); v = (c - cs[j]) / (cs[j + 1] - cs[j])
    out = 0; w = 0
    for a, b, k in ((i, j, (1 - u) * (1 - v)), (i + 1, j, u * (1 - v)), (i, j + 1, (1 - u) * v), (i + 1, j + 1, u * v)):
        key = 'r%d_c%d' % (rs[a], cs[b])
        if key in d:
            out = out + k * d[key]; w += k
    return out / w


def prf_eval(P, xs, ys, xp, yp):
    xs = np.atleast_1d(xs)[:, None]; ys = np.atleast_1d(ys)[:, None]
    cx = 58 + 9 * (xp[None] - xs); cy = 58 + 9 * (yp[None] - ys)
    return map_coordinates(P, [cy.ravel(), cx.ravel()], order=1, mode='constant', cval=0.).reshape(cx.shape)


def tmag(g):
    c = g.phot_bp_mean_mag - g.phot_rp_mean_mag; G = g.phot_g_mean_mag
    t = G - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473
    return np.where(np.isfinite(c), np.where((c > -1) & (c < 6), t, G - 0.43), G - 0.43)


def stars(tic):
    g = pd.read_csv(AUX + 'gaia/%d.csv' % tic)
    g['T'] = tmag(g); g['pmra'] = g.pmra.fillna(0); g['pmdec'] = g.pmdec.fillna(0)
    ra, dec = RADEC[tic]
    d = np.hypot((g.ra - ra) * np.cos(np.radians(dec)), g.dec - dec) * 3600
    # the target is the bright star with the right proper motion
    ok = (np.hypot(g.pmra - PM[tic][0], g.pmdec - PM[tic][1]) < 25) & (np.abs(g['T'] - TM[tic]) < 1.0) & (d < 12)
    assert ok.sum() == 1, (tic, ok.sum(), g[d < 12])
    it = int(np.where(ok)[0][0])
    g['sep'] = np.hypot((g.ra - g.ra[it]) * np.cos(np.radians(dec)), g.dec - g.dec[it]) * 3600
    keep = (g['T'] < 20.0) | (np.arange(len(g)) == it)
    g = g[keep].reset_index(drop=True)
    it = int(np.argmin(g.sep.values))
    return g, it


def one(tic, s, g, it, verbose=True):
    z = np.load(CUT + '%d_s%04d.npz' % (tic, s), allow_pickle=True)
    kind = str(z['kind']); exp = float(z['exp']); cam, ccd = int(z['cam']), int(z['ccd'])
    t = z['t'].astype(float); f = z['f'].astype(np.float64); q = z['q'].astype(int)
    t = t + time_fix(z, *RADEC[tic]) / 86400.
    N, ny, nx = f.shape
    F = f.reshape(N, -1)
    ok = np.isfinite(t) & ((q & BAD) == 0)
    good = np.isfinite(F[ok]).mean(0) > 0.98
    ok &= np.isfinite(F[:, good]).all(1) & (np.abs(F[:, good]).sum(1) > 0)
    t, F, q = t[ok], F[ok], q[ok]
    F[:, ~good] = 0
    yy, xx = np.mgrid[0:ny, 0:nx]; xp = xx.ravel().astype(float); yp = yy.ravel().astype(float)
    W = wcs_of(z)
    yr = 2018.56 + (np.median(t) - 1325) / 365.25 - 2016.0
    ra = g.ra + g.pmra / 3.6e6 * yr / np.cos(np.radians(g.dec)); de = g.dec + g.pmdec / 3.6e6 * yr
    x, y = W.all_world2pix(ra.values, de.values, 0)
    P = prf_at(s, cam, ccd, float(z['r0']) + ny / 2, float(z['c0']) + nx / 2)
    fl = 10**(-0.4 * (g['T'].values - 20.44))
    med = np.median(F[::max(1, len(F) // 500)], 0)
    # register the catalogue scene on the mean picture (shift + scale + plane), then the target alone
    dx = dy = 0.; r = np.hypot(xp - x[it], yp - y[it]); use = good & (r < 5.0)
    for _ in range(6):
        sc = fl @ prf_eval(P, x + dx, y + dy, xp, yp)
        gx = (fl @ prf_eval(P, x + dx + .05, y + dy, xp, yp) - fl @ prf_eval(P, x + dx - .05, y + dy, xp, yp)) / .1
        gy = (fl @ prf_eval(P, x + dx, y + dy + .05, xp, yp) - fl @ prf_eval(P, x + dx, y + dy - .05, xp, yp)) / .1
        X = np.c_[sc, gx, gy, np.ones(len(sc)), xp - x[it], yp - y[it]][use]; w = 1 / np.sqrt(np.maximum(sc[use], 1) + 100)
        c = np.linalg.lstsq(X * w[:, None], med[use] * w, rcond=None)[0]
        dx = np.clip(dx + np.clip(c[1] / max(c[0], .2), -.3, .3), -1, 1); dy = np.clip(dy + np.clip(c[2] / max(c[0], .2), -.3, .3), -1, 1)
    scale = float(c[0]); px, py = x + dx, y + dy
    PP = prf_eval(P, px, py, xp, yp); sf = scale if 0.7 < scale < 1.4 else 1.0
    Tpix = fl[it] * sf * PP[it]; Opix = sf * (fl @ PP) - Tpix
    # sky: plane through the faintest pixels away from the star, robust
    lev = np.where(good, med, np.inf); far = good & (np.hypot(xp - px[it], yp - py[it]) > 3.0)
    idx = np.where(far)[0]; nb = max(25, int(0.35 * len(idx))); fa = idx[np.argsort((Tpix + Opix)[idx])[:nb]]
    mm = np.median(med[fa]); sd = 1.4826 * np.median(np.abs(med[fa] - mm)) + 1e-3; fa = fa[np.abs(med[fa] - mm) < 4 * sd]
    dm = F[:, fa] - med[fa]                                     # difference to the mean picture: star light in the sky pixels cancels
    A = np.c_[np.ones(len(fa)), xp[fa] - px[it], yp[fa] - py[it]]
    cb = np.linalg.pinv(A) @ dm.T                                # plane of the sky change
    skyp = (np.c_[np.ones(len(xp)), xp - px[it], yp - py[it]] @ cb).T
    sky0 = float(np.percentile(med[fa], 20))
    G = F - skyp - sky0
    b = cb[0] + sky0
    skymed = np.median(dm, 1)                                    # alternative: plain median sky
    # per frame scene fit: target amplitude, scene shift, constant
    sc = sf * (fl @ PP)
    gx = sf * (fl @ prf_eval(P, px + .05, py, xp, yp) - fl @ prf_eval(P, px - .05, py, xp, yp)) / .1
    gy = sf * (fl @ prf_eval(P, px, py + .05, xp, yp) - fl @ prf_eval(P, px, py - .05, xp, yp)) / .1
    u2 = good & (np.hypot(xp - px[it], yp - py[it]) < 4.0)
    X = np.c_[PP[it], gx, gy, np.ones(len(sc))][u2]; w = 1 / (sc[u2] + max(sky0, 20) + 40)
    H = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T); par = H @ (G - np.median(G, 0))[:, u2].T
    psf = 1 + par[0] / (fl[it] * sf); jx, jy = par[1], par[2]
    # simultaneous fit of the target and its bright neighbours (difference images): variations of the neighbours do not leak in
    near_b = [k for k in np.argsort(g.sep.values) if k != it and 6 < g.sep[k] < 40 and g['T'][k] < g['T'][it] + 3.0 and -0.5 < px[k] < nx - .5 and -0.5 < py[k] < ny - .5][:4]
    u3 = good & (np.hypot(xp - px[it], yp - py[it]) < 5.0)
    X3 = np.c_[PP[it], PP[near_b].T, gx, gy, np.ones(len(sc)), xp - px[it], yp - py[it]][u3]; w3 = 1 / (sc[u3] + max(sky0, 20) + 40)
    H3 = np.linalg.solve((X3 * w3[:, None]).T @ X3 + 1e-12 * np.eye(X3.shape[1]), (X3 * w3[:, None]).T); par3 = H3 @ (F - med)[:, u3].T
    mpsf = 1 + (par3[0] - np.median(par3[0])) / (fl[it] * sf)
    nbf = [1 + (par3[1 + i] - np.median(par3[1 + i])) / (fl[k] * sf) for i, k in enumerate(near_b)]
    # apertures
    rr = np.hypot(xp - px[it], yp - py[it]); nv = sc + max(sky0, 20) + 40
    cand = np.where(good & (rr < 3.0) & (Tpix > 0.3 * (Tpix + Opix)))[0]
    if len(cand) < 3:
        cand = np.where(good & (rr < 1.8))[0]
    od = cand[np.argsort(-(Tpix / np.sqrt(nv))[cand])]
    snr = np.cumsum(Tpix[od]) / np.sqrt(np.cumsum(nv[od])); n = int(np.clip(np.argmax(snr) + 1, 4, 14))
    ap_opt = od[:n]; ap_core = od[:max(3, n // 2)]; ap_wide = np.where(good & (rr < 2.6))[0]

    def flux(ap, GG):
        y_ = GG[:, ap].sum(1)
        return 1 + (y_ - np.median(y_)) / Tpix[ap].sum()
    G2 = F - skymed[:, None] - sky0
    out = dict(t=t, q=q, opt=flux(ap_opt, G), core=flux(ap_core, G), wide=flux(ap_wide, G), optm=flux(ap_opt, G2), psf=psf, mpsf=mpsf, sky=b, jx=jx, jy=jy)
    for i in range(len(near_b)):
        out['nb%d' % i] = nbf[i]
    info = dict(exp=exp, kind=kind, cam=cam, ccd=ccd, scale=scale, dx=dx, dy=dy, nopt=len(ap_opt), ncore=len(ap_core), nwide=len(ap_wide), fracT_opt=Tpix[ap_opt].sum() / (Tpix + Opix)[ap_opt].sum(),
                fracT_core=Tpix[ap_core].sum() / (Tpix + Opix)[ap_core].sum(), fracT_wide=Tpix[ap_wide].sum() / (Tpix + Opix)[ap_wide].sum(), fT=fl[it] * sf, sky0=sky0, encl=PP[it][ap_opt].sum(), nsky=len(fa), nbsep=np.array([g.sep[k] for k in near_b]), nbT=np.array([g['T'][k] for k in near_b]))
    if verbose:
        print('TIC %d S%d %s exp %.0f s, scale %.2f shift %.2f %.2f, pixels opt/core/wide %d/%d/%d, target share of light %.2f/%.2f/%.2f, sky %.0f e/s/px, n=%d' % (tic, s, kind, exp, scale, dx, dy, len(ap_opt), len(ap_core), len(ap_wide), info['fracT_opt'], info['fracT_core'], info['fracT_wide'], sky0, len(t)), flush=True)
    return out, info


if __name__ == '__main__':
    for tic in T3:
        g, it = stars(tic); D = {}
        nb = g[(g.sep > 0.1) & (g.sep < 45)].sort_values('T').head(6)
        print('TIC', tic, 'T(Gaia) %.2f' % g['T'][it], 'brightest neighbours within 45 arcsec:', ['%.0f" T=%.1f' % (a, b) for a, b in zip(nb.sep, nb['T'])])
        for s in T3[tic]:
            o, i = one(tic, s, g, it)
            for k, v in o.items():
                D['s%d_%s' % (s, k)] = v
            for k, v in i.items():
                D['s%d_i_%s' % (s, k)] = v
        np.savez(OUT + 'phot_%d.npz' % tic, sectors=np.array(T3[tic]), **D)
