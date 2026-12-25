# A clock in the same pictures: the pulsating star 16 arcsec from system 1.  If the spacecraft clock or the time stamps were off in a sector,
# its pulsation phases would jump by the same number of minutes.
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
from drive import *
from astropy.timeseries import LombScargle


def fit_phases(S, freqs, pl, kn=0.9):
    A = design(S, kn); nb_ = A.shape[1]; t = S.t
    for f in freqs:
        A = np.c_[A, np.sin(2 * np.pi * f * (t - 3000.)), np.cos(2 * np.pi * f * (t - 3000.))]
    use = ~near(t, pl, 1.5, S.exp); m, sg, u = fit_out(S, A, use); w = 1 / S.e; Au = A[u] * w[u, None]; G_ = Au.T @ Au + ridge(A); c = np.linalg.solve(G_, Au.T @ (S.y[u] * w[u])); C = np.linalg.inv(G_) * sg**2; out = []
    for i in range(len(freqs)):
        a, b = c[nb_ + 2 * i], c[nb_ + 2 * i + 1]; V = C[nb_ + 2 * i:nb_ + 2 * i + 2, nb_ + 2 * i:nb_ + 2 * i + 2]; amp = np.hypot(a, b); ph = np.arctan2(b, a) / 2 / np.pi; g = np.array([-b, a]) / amp**2 / 2 / np.pi; x = np.sinc(freqs[i] * S.exp); out.append((amp / x, ph, np.sqrt(g @ V @ g)))
    return np.array(out)


if __name__ == '__main__':
    pl = SYS[1]['pl']; fr = list(FRQ1); L = load_real(1, 'opt'); tm = np.array([np.average(S.t) for S in L]); ss = np.array([S.s for S in L])
    # refine the four strongest frequencies: phases of sectors 99-103 first, then the older sectors one after the other
    for it in range(3):
        F = np.array([fit_phases(S, fr, pl) for S in L]); new = list(fr)
        for m in range(4):
            order = [i for i in np.argsort(-tm)]; f0 = fr[m]; ph = F[:, m, 1]; e = np.maximum(F[:, m, 2] * 1.6, 0.004)
            used = [i for i in order if ss[i] >= 99]; rest = [i for i in order if ss[i] < 99]
            # phases are phi = f0 (t-3000) + ph -> true cycles f (t-3000)+c : ph - (df)(t-3000) - c = integer
            def solve_(idx, df0):
                best = None
                for df in np.linspace(df0 - .002, df0 + .002, 4001) if len(idx) <= 5 else np.linspace(df0 - 3e-4, df0 + 3e-4, 6001):
                    r = ph[idx] - df * (tm[idx] - 3000.); c = np.angle(np.sum(np.exp(2j * np.pi * r) / e[idx]**2)) / 2 / np.pi; q = (r - c + .5) % 1 - .5; x = ((q / e[idx])**2).sum()
                    if best is None or x < best[0]:
                        best = (x, df, c)
                return best
            b = solve_(used, 0.);
            for i in rest:
                used = used + [i]; b = solve_(used, b[1])
            new[m] = f0 + b[1]
        fr = new
    F = np.array([fit_phases(S, fr, pl) for S in L]); print('refined frequencies', np.round(fr[:4], 6))
    T = []
    for m in range(4):
        ph, e = F[:, m, 1], np.maximum(F[:, m, 2] * 1.6, 0.002); best = None
        for df in np.linspace(-2e-5, 2e-5, 801):
            r = ph - df * (tm - 3000); c = np.angle(np.sum(np.exp(2j * np.pi * r) / e**2)) / 2 / np.pi; q = (r - c + .5) % 1 - .5; x = ((q / e)**2).sum()
            if best is None or x < best[0]:
                best = (x, df, q)
        # phase later by q cycles in sin(2 pi f t + 2 pi ph): wave EARLIER by q/f days -> time offset of the clock in minutes = q/f
        mins = best[2] / fr[m] * 1440; em = e / fr[m] * 1440; T.append((mins, em)); print('mode %.5f/d amp %s ppm | arrival offsets (min): %s | chi2 %.1f' % (fr[m], np.round(F[:, m, 0] * 1e6).astype(int), ' '.join('S%d %+.1f+-%.1f' % z for z in zip(ss, mins, em)), best[0]))
    T = np.array(T); w = 1 / T[:, 1]**2; mean = (T[:, 0] * w).sum(0) / w.sum(0); err = 1 / np.sqrt(w.sum(0)); sc = np.sqrt((((T[:, 0] - mean) / T[:, 1])**2).sum(0) / 3); print('all four modes: ' + ' '.join('S%d %+.2f+-%.2f (scatter x%.1f)' % z for z in zip(ss, mean, err, sc)))
    T3_ = T[:2]; w = 1 / T3_[:, 1]**2; mean = (T3_[:, 0] * w).sum(0) / w.sum(0); err = 1 / np.sqrt(w.sum(0)); print('two strongest:  ' + ' '.join('S%d %+.2f+-%.2f' % z for z in zip(ss, mean, err)))
