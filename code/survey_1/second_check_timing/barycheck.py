# Are the time stamps right?  The FFI cut-outs carry the barycentric correction of the CCD centre, not of the star.
# This computes the missing difference and tests it: after the correction all CCDs of one sector must share one time grid.
import numpy as np, glob, os, warnings
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
CUT = '/home/claude/skeptic/tess/cut/'
OUT = '/home/claude/skeptic/ttv/'
T3 = {42515308: (12, 38, 65, 99, 100, 101, 102, 103), 401854047: (8, 9, 35, 36, 62, 63, 89, 90, 111), 118391363: (18, 42, 43, 44, 58, 70, 71, 85)}
RADEC = {42515308: (228.62367, -57.88884), 401854047: (136.19932, -48.85668), 118391363: (36.99277, 25.04797)}


def roemer(t_btjd, ra, dec):
    """light travel time (s) from the Earth to the solar system barycentre along the star direction"""
    T = Time(np.asarray(t_btjd) + 2457000., format='jd', scale='tdb')
    p = get_body_barycentric('earth', T, ephemeris='builtin').xyz.to_value(u.m)
    r, d = np.radians(ra), np.radians(dec)
    n = np.array([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
    return (n @ p) / 299792458.0


def wcs_of(z):
    h = z['wcs']
    return WCS(fits.Header.fromstring(h.item() if hasattr(h, 'item') else str(h)), naxis=2)


def ccd_centre(z):
    """sky position of the centre of the science area (columns 45-2092, rows 1-2048), linear extrapolation of the cut-out WCS"""
    W = wcs_of(z)
    c0, r0 = float(z['c0']), float(z['r0'])
    ra, dec = W.all_pix2world(1068.5 - c0, 1024.5 - r0, 0)
    return float(ra), float(dec)


def time_fix(z, ra, dec):
    """seconds to be added to the stored times so that they are barycentric for the star itself"""
    t = z['t']
    out = np.full(len(t), 0.0)
    if str(z['kind']) == 'tpf':
        return out
    ok = np.isfinite(t)
    rc = ccd_centre(z)
    out[ok] = roemer(t[ok], ra, dec) - roemer(t[ok], *rc)
    return out


if __name__ == '__main__':
    secs = sorted(set(sum([list(v) for v in T3.values()], [])))
    for s in secs:
        ref = None
        res = []
        for f in sorted(glob.glob(CUT + '*_s%04d.npz' % s)):
            z = np.load(f, allow_pickle=True)
            t = z['t']
            ok = np.isfinite(t)
            t = t[ok]
            W = wcs_of(z)
            ny, nx = z['f'].shape[1:]
            ra, dec = W.all_pix2world((nx - 1) / 2., (ny - 1) / 2., 0)
            if str(z['kind']) == 'ffi':
                rc = ccd_centre(z)
                tsc = t - roemer(t, *rc) / 86400.
                sep = np.hypot((rc[0] - ra) * np.cos(np.radians(dec)), rc[1] - dec)
            else:
                tsc = t - roemer(t, float(ra), float(dec)) / 86400.
                sep = 0
            c = float(z['exp'])
            if ref is None:
                ref = tsc
            j = np.clip(np.searchsorted(ref, tsc), 1, len(ref) - 1)
            d = np.where(np.abs(ref[j] - tsc) < np.abs(ref[j - 1] - tsc), tsc - ref[j], tsc - ref[j - 1]) * 86400
            k = np.abs(d) < 0.75 * c
            m = max(5, k.sum() // 20)
            tic = int(os.path.basename(f).split('_')[0])
            fx = time_fix(z, *RADEC[tic])[ok] if tic in RADEC else np.zeros(2)
            res.append('%s%d %s %d.%d sep %.1f deg: %.2f / %.2f s%s' % ('*' if tic in T3 and s in T3[tic] else ' ', tic, str(z['kind']), int(z['cam']), int(z['ccd']), sep, np.median(d[k][:m]) if k.any() else np.nan, np.median(d[k][-m:]) if k.any() else np.nan, (' | correction applied to star %.1f .. %.1f s' % (fx[0], fx[-1])) if tic in RADEC else ''))
        print('sector', s)
        for r in res:
            print('  ', r)
