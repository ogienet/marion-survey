"""Marion-G67 b (EPIC 202137680): the dip of March 12, 2014, from before K2 pointed steadily.
1. The raw pixels of campaign 0 are read from MAST. The star drifts by up to two pixels in March, so its motion is taken out with the pixels themselves
   (first- and second-order pixel level decorrelation, together with a fourth-order curve in time), with the dip left out of the fit.
2. The dip is measured there, against boxes of the same length at all other times of March 12 to 15.
3. The year is fitted to the three dips in the published EVEREST light curve (give its FITS file as the first argument)."""
import sys, io, gzip, itertools, numpy as np, requests, batman
from astropy.io import fits
from scipy.optimize import minimize
RS, MS, DUR = .56, .56, 3.4 / 24
P3, T3 = 18.6702, 2456784.8324                                            # result of step 3
URL = 'https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c0/202100000/37000/ktwo202137680-c00_lpd-targ.fits.gz'

def transit(t, T0, P, k2, b, exp=29.4 / 1440):
    p = batman.TransitParams(); p.t0 = T0; p.per = P; p.rp = np.sqrt(k2); a = 4.2083 * MS ** (1 / 3) * P ** (2 / 3) / RS
    p.a = a; p.inc = np.degrees(np.arccos(b / a)); p.ecc = 0; p.w = 90; p.u = [.45, .25]; p.limb_dark = 'quadratic'
    return batman.TransitModel(p, t, supersample_factor=7, exp_time=exp).light_curve(p) - 1

def march():
    d = fits.open(io.BytesIO(gzip.decompress(requests.get(URL, timeout=120).content)))[1].data
    t = d['TIME'].astype(float) + 2454833; F = d['FLUX'].astype(float); ny, nx = F.shape[1:]; yy, xx = np.mgrid[:ny, :nx]
    med = np.nanmedian(F[np.isfinite(t) & (t > 2456774)], axis=0); day = np.isfinite(t) & np.isfinite(F).any(axis=(1, 2)) & (t > 2456728.5) & (t < 2456732.45)
    sky = (np.hypot(xx - 7.5, yy - 9) > 6.5) & (np.hypot(xx - 4.2, yy - 10.8) > 5) & np.isfinite(med) & (med < 60)
    star = np.zeros((ny, nx), bool); star[6:11, 7:11] = True              # rows 6-10, columns 7-10: the star, without its brighter neighbor
    ts = t[day]; P_ = F[day][:, star] - np.nanmedian(F[day][:, sky], axis=1)[:, None]; tot = P_.sum(1); y = tot / np.median(tot)
    X = P_ / tot[:, None]; X = X - X.mean(0); U = np.linalg.svd(X, full_matrices=False)[0]; R = [U[:, i] for i in range(12)]
    Q = np.array([U[:, i] * U[:, j] for i in range(6) for j in range(i, 6)]).T; Q = Q - Q.mean(0); V = np.linalg.svd(Q, full_matrices=False)[0]; R += [V[:, i] for i in range(8)]
    x = (ts - ts.mean()) / (np.ptp(ts) / 2); A = np.vstack([x ** k for k in range(5)] + R).T
    def box(tc, h=.45 * DUR):
        b = (abs(ts - tc) < h).astype(float); part = (abs(ts - tc) >= h) & (abs(ts - tc) < .62 * DUR); use = ~part; D = np.column_stack([A, -b])
        for _ in range(4):
            c = np.linalg.lstsq(D[use], y[use], rcond=None)[0]; r = y - D @ c; s = 1.4826 * np.median(abs(r[use] - np.median(r[use]))); use = (~part) & (abs(r) < 4.5 * s)
        return c[-1] * 100, int((b * use).sum())
    tc = T3 - 3 * P3; g = np.arange(ts[0] + .12, ts[-1] - .12, .0408); v = np.array([box(q) for q in g]); far = (v[:, 1] >= 5) & (abs(g - tc) > .25)
    sc = 1.4826 * np.median(abs(v[far, 0] - np.median(v[far, 0]))); d0 = box(tc)[0]
    print(f'raw pixels, March 12: mean depth {d0:.3f}% +- {sc:.3f}% = {d0 / sc:.1f} sigma; deepest box elsewhere {v[far, 0].max():.3f}%')

def year(path):
    d = fits.open(path)[1].data; t = np.array(d['TIME'], float) + 2454833; y = np.array(d['FLUX'], float); k = np.isfinite(t) & np.isfinite(y) & (np.array(d['QUALITY']) == 0); t, y = t[k], y[k]; s = .00028
    W = [(t[m], y[m] / np.median(y[m]) - 1, np.vander((t[m] - c) / .55, 3)) for c in (2456728.826, 2456784.84, 2456803.51) for m in [abs(t - c) < .55]]
    def chi(q, P=None, T0=None):
        T0 = 2456784.84 + q[0] / 100 if T0 is None else T0; P = 18.665 + q[1] / 100 if P is None else P; c = 0
        for x, f, A in W:
            r = f - transit(x, T0, P, abs(q[2]) * 1e-3, min(abs(q[3]), .98)); r = r - A @ np.linalg.lstsq(A, r, rcond=None)[0]; c += (np.clip(r, -5 * s, 5 * s) ** 2).sum() / s ** 2
        return c
    best = min((minimize(chi, q0, method='Nelder-Mead', options=dict(maxiter=900)) for q0 in itertools.product((-1, 1), (-1.5, 0, 1), (1.,), (.2, .7))), key=lambda r: r.fun)
    print(f'EVEREST, three dips: year {18.665 + best.x[1] / 100:.4f} days, T0 {2456784.84 + best.x[0] / 100:.4f}, squared radius ratio {abs(best.x[2]) * .1:.4f}%, chi2 {best.fun:.1f}')

if __name__ == '__main__':
    march()
    if len(sys.argv) > 1: year(sys.argv[1])
