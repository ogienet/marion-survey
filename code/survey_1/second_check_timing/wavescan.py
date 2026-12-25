# Free wave period: joint fit of both planets' dip curves with one common period, free amplitude and phase for each planet plus straight lines.
from physics import *


def wls(res, p):
    n = res[p]['n']; m, e = [], []
    for j in range(len(n)):
        _, a, b = summary(res[p]['L'][j]); m.append(a); e.append(max(b, 1.) if n[j] else 1e6)
    return np.array(m), np.array(e), sector_times(res, p)


def chi(D, Q, p, drop=(), secs=None):
    m, e, t = D[p]; g = np.isfinite(t) & (e < 1e5) & ~np.isin(secs, drop); m, e, t = m[g], e[g], t[g]; x = (t - 2900.) / 1000; A = np.c_[np.ones(len(t)), x]
    if Q:
        A = np.c_[A, np.sin(2 * np.pi * t / Q), np.cos(2 * np.pi * t / Q)]
    c, *_ = np.linalg.lstsq(A / e[:, None], m / e, rcond=None); r = (m - A @ c) / e; return (r**2).sum(), c, r


def scan(res, lab):
    D = {p: wls(res, p) for p in 'bc'}; s = res['secs']; print(lab, 'lines only: chi2 b %.1f c %.1f' % (chi(D, 0, 'b', secs=s)[0], chi(D, 0, 'c', secs=s)[0]))
    Qs = 1 / np.linspace(1 / 1500., 1 / 60., 4000); X = np.array([[chi(D, Q, 'b', secs=s)[0], chi(D, Q, 'c', secs=s)[0]] for Q in Qs]); S = X.sum(1); k = [i for i in range(1, len(S) - 1) if S[i] < S[i - 1] and S[i] < S[i + 1]]
    for i in sorted(k, key=lambda i: S[i])[:7]:
        cb, cc = chi(D, Qs[i], 'b', secs=s)[1], chi(D, Qs[i], 'c', secs=s)[1]; print('   Q=%.1f d chi2 b %.1f c %.1f | amp b %.1f c %.1f min, phase difference %.0f deg' % (Qs[i], X[i, 0], X[i, 1], np.hypot(cb[2], cb[3]), np.hypot(cc[2], cc[3]), np.degrees((np.arctan2(cb[3], cb[2]) - np.arctan2(cc[3], cc[2])) % (2 * np.pi))))
    Q = psup(res['k']); b, c = chi(D, Q, 'b', secs=s), chi(D, Q, 'c', secs=s); print('   expected period %.1f d: chi2 b %.1f c %.1f, amp b %.1f c %.1f, residuals (sigma) b %s c %s' % (Q, b[0], c[0], np.hypot(*b[1][2:]), np.hypot(*c[1][2:]), np.round(b[2], 1), np.round(c[2], 1)), flush=True)


if __name__ == '__main__':
    for tag in ('1_B_opt', '1_A_opt', '4_B_opt', '4_A_opt'):
        scan(pickle.load(open(OUT + 'res_%s.pkl' % tag, 'rb')), tag)
