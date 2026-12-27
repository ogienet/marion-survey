"""Three Marion stars are on the long list of Kostov et al. 2025 (VizieR J/ApJS/279/50, table 2): stars for which a neural network saw
dips in TESS light that look like eclipses. The list has no periods and nobody checked it. Is there a deep dip in the light?

For every sector with a light curve by NASA's TESS-SPOC team this program
  1. takes the median of the light over half hours and divides by a running median of one day,
  2. looks for the strongest repeating dip with a period between 0.3 days and half the sector (boxes of one and two hours),
  3. looks for dips at the period of our candidate, with any start time,
  4. puts in fake dips of 1.5 hours and counts how many of 20 come out stronger than anything in the real light.

python tess_light_of_flagged_stars.py <folder for the downloaded files> <out.csv>
December 26, 2026. Run by Claude for the Marion Survey."""
import csv, io, os, sys, urllib.error, urllib.request
from multiprocessing import Pool
import numpy as np
from astropy.io import fits

STARS = {  # name: TIC number, period of our candidate in days, sectors with TESS-SPOC light, depths of the fake dips
    'Marion-28 b': (257063375, 4.387496, (14, 15, 16, 20, 21, 22, 40, 41, 47, 48, 49, 53, 56, 60, 74, 75, 76, 80, 83), (.01, .02, .03)),
    'Marion-35 b': (386621619, 2.080802, (44, 45, 71), (.005, .01, .02)),
    'Marion-98 b': (251019598, 1.090857, (42, 70), (.0005, .001, .002))}
PERIODS = (1.0, 2.0, 4.0, 8.0); TRIES = 20
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/tess-spoc/s{s:04d}/target/{p}/hlsp_tess-spoc_tess_phot_{t}-s{s:04d}_tess_v1_lc.fits'


def light(folder, tic, s):
    t = f'{tic:016d}'; f = os.path.join(folder, f'{tic}_{s}.fits')
    if not os.path.exists(f):
        with urllib.request.urlopen(MAST.format(s=s, t=t, p='/'.join(t[i:i + 4] for i in (0, 4, 8, 12))), timeout=180) as r: open(f, 'wb').write(r.read())
    with fits.open(f) as h: d = h[1].data; x, y, q = (np.array(d[k], float) for k in ('TIME', 'PDCSAP_FLUX', 'QUALITY'))
    ok = np.isfinite(x) & np.isfinite(y) & (q == 0); return x[ok], y[ok] / np.median(y[ok])


def flat(t, y):
    b = np.floor(t * 48).astype(int); cut = np.flatnonzero(np.diff(b)) + 1
    T = np.array([a.mean() for a in np.split(t, cut)]); Y = np.array([np.median(a) for a in np.split(y, cut)])
    Y = Y / np.array([np.median(Y[abs(T - x) < .5]) for x in T]); s = 1.4826 * np.median(abs(Y - 1)); g = Y < 1 + 4 * s; return T[g], Y[g], s


def power(T, Y, s, P, d):
    """Strongest box of length d (days) at period P, for any start time: (sigma, depth)"""
    n = max(int(P * 48), 12); b = ((T % P) / P * n).astype(int) % n; w = np.bincount(b, minlength=n).astype(float); q = np.bincount(b, 1 - Y, n); k = max(int(round(d / P * n)), 1)
    cw = np.concatenate([[0], np.cumsum(np.concatenate([w, w]))]); cs = np.concatenate([[0], np.cumsum(np.concatenate([q, q]))]); a = cw[k:k + n] - cw[:n]; c = cs[k:k + n] - cs[:n]
    with np.errstate(all='ignore'): D = c / a - (q.sum() - c) / (len(T) - a); z = D / (s * np.sqrt(1 / a + 1 / (len(T) - a)))
    z[~np.isfinite(z)] = -9; i = z.argmax(); return z[i], D[i]


def at(T, Y, s, P): return max(power(T, Y, s, P * (1 + e), d) for e in (-.001, 0, .001) for d in (1 / 24, 2 / 24))


def one(job):
    folder, name, s = job; tic, own, _, depths = STARS[name]; t, y = light(folder, tic, s); T, Y, sc = flat(t, y); rng = np.random.default_rng(s); span = T.max() - T.min()
    best = max((max(power(T, Y, sc, 1 / f, d) for d in (1 / 24, 2 / 24))[0], 1 / f) for f in np.arange(2 / span, 1 / .3, .25 / 24 / span)); o = at(T, Y, sc, own); rows = []
    for dep in depths:
        r = dict(candidate=name, star=f'TIC {tic}', sector=s, half_hours=len(T), scatter_ppm=round(1e6 * sc), strongest_repeating_dip_sigma=round(best[0], 1), its_period_d=round(best[1], 3),
                 best_dip_at_our_period_sigma=round(o[0], 1), best_dip_at_our_period_percent=round(100 * o[1], 3), fake_dip_percent=100 * dep, fakes_per_period=TRIES)
        for P in PERIODS:
            n = 0
            for _ in range(TRIES):
                x = (t - rng.uniform(0, P) + P / 2) % P - P / 2; n += at(*flat(t, y * np.where(abs(x) < .75 / 24, 1 - dep, 1)), P)[0] > best[0]
            r[f'found_at_{P:g}_d'] = n
        rows.append(r)
    return rows


if __name__ == '__main__':
    folder, out = sys.argv[1:3]; os.makedirs(folder, exist_ok=True); jobs = [(folder, n, s) for n, v in STARS.items() for s in v[2]]; R = []
    with Pool(os.cpu_count()) as p:
        for r in p.imap(one, jobs): R += r; print(r[0]['candidate'], r[0]['sector'], {k: v for k, v in r[0].items() if 'dip' in k and 'fake' not in k}, [[x[f'found_at_{P:g}_d'] for P in PERIODS] for x in r], flush=True)
    with open(out, 'w', newline='') as f: w = csv.DictWriter(f, R[0].keys()); w.writeheader(); w.writerows(R)
