# Cleaning and detrending.  The dips of both planets and +-2 h (or more) around them never enter a detrending fit.
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import numpy as np, pandas as pd, sys, warnings
warnings.filterwarnings('ignore')
from scipy.interpolate import BSpline
sys.path.insert(0, '/home/claude/skeptic/ttv')
from systems import SYS, OUT


class Sec:
    pass


def mad(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def phase(t, P, T0):
    """time from the nearest expected dip centre (days)"""
    return (t - T0 + P / 2) % P - P / 2


def near(t, pl, pad_h, exp_d):
    m = np.zeros(len(t), bool)
    for (P, T0, D, dep) in pl.values():
        m |= np.abs(phase(t, P, T0)) < (D / 2 + pad_h) / 24 + exp_d / 2
    return m


def rmed(t, y, w):
    """running median in a time window w (days)"""
    n = max(5, int(round(w / np.median(np.diff(t))))) | 1
    return pd.Series(y).rolling(n, center=True, min_periods=3).median().values


def load_real(k, ft='opt', stray=True):
    """sectors of system k as cleaned arrays; ft: opt, core, wide, psf, optm (median sky)"""
    S0 = SYS[k]; z = np.load(OUT + 'phot_%d.npz' % S0['tic'], allow_pickle=True); out = []
    for s in S0['secs']:
        S = Sec(); S.s = s; g = lambda n: z['s%d_%s' % (s, n)]
        S.t = g('t').astype(float); S.y = g(ft).astype(float); S.exp = float(g('i_exp')) / 86400.; q = g('q')
        S.sky, S.jx, S.jy = g('sky').astype(float), g('jx').astype(float), g('jy').astype(float)
        prot = near(S.t, S0['pl'], 0.75, S.exp)                # where dips may lie: only one-sided cleaning
        ok = np.ones(len(S.t), bool)
        if stray:
            ok &= (q & (2048 | 16384)) == 0
        # bright sky
        b = S.sky; lo = np.percentile(b, 10); mb = np.median(b); ok &= b < mb + max(5 * (mb - lo), 0.7 * abs(mb))
        S.nsky = int((~ok).sum())
        ok &= np.isfinite(S.y)
        for _ in range(2):
            t, y = S.t[ok], S.y[ok]; r = y - rmed(t, y, 0.35); sg = mad(np.diff(r)) / np.sqrt(2)
            r3 = pd.Series(r).rolling(3, center=True, min_periods=1).median().values
            p = prot[ok]
            bad = (r > 4.5 * sg) | ((r < -4.5 * sg) & ~p) | ((r < -6.5 * sg) & p)
            fl = r3 > 3.0 * sg                                 # three points high in a row: flare
            fl |= np.r_[False, fl[:-1]] | np.r_[False, False, fl[:-2]] | np.r_[fl[1:], False]
            bad |= fl
            i = np.where(ok)[0]; ok[i[bad]] = False
        # noisy stretches: scatter of neighbouring points in blocks of 0.25 d
        t, y = S.t[ok], S.y[ok]; d = np.abs(np.diff(y, prepend=y[0])); blk = np.floor((t - t[0]) / 0.25).astype(int)
        qn = pd.Series(d).groupby(blk).transform('median').values; i = np.where(ok)[0]; ok[i[qn > 1.8 * np.median(d)]] = False
        S.frac = ok.mean()
        for a in ('t', 'y', 'sky', 'jx', 'jy'):
            setattr(S, a, getattr(S, a)[ok])
        S.e = np.ones(len(S.t)); out.append(S)
    return out


def load_syn(k, cutreal=True):
    """synthetic files.  Their noise is that of system 1's star (same neighbour pulsations): the places of its own real dips are cut out"""
    d = pd.read_csv(OUT + SYS[k]['csv']); out = []
    for s, g in d.groupby('sector'):
        S = Sec(); S.s = int(s); S.t = g.time_btjd.values.astype(float); S.y = g.flux.values.astype(float)
        S.exp = float(g.exposure_min.iloc[0]) / 1440.
        if cutreal:
            q = ~near(S.t, SYS[1]['pl'], 0.6, S.exp); S.t = S.t[q]; S.y = S.y[q]; g = g[q]
        e = g.flux_err.values; S.e = e / np.median(e); S.sky = S.jx = S.jy = None; S.frac = 1.; S.nsky = 0
        out.append(S)
    return out


def bspl(t, kn, gap=0.18):
    """cubic B-spline columns with knots every kn days, broken at gaps"""
    cols = []; g = np.where(np.diff(t) > gap)[0]; ed = np.r_[0, g + 1, len(t)]
    for a, b in zip(ed[:-1], ed[1:]):
        lo, hi = t[a] - 1e-6, t[b - 1] + 1e-6; k = 3
        if b - a < 8 or hi - lo < 0.15:
            c = np.zeros(len(t)); c[a:b] = 1; cols.append(c[:, None]); continue
        n = max(1, int(round((hi - lo) / kn))); K = np.r_[[lo] * k, np.linspace(lo, hi, n + 1), [hi] * k]
        M = np.zeros((len(t), n + k)); M[a:b] = BSpline.design_matrix(t[a:b], K, k).toarray(); cols.append(M)
    return np.hstack(cols)


def zs(v):
    m = np.median(v); s = mad(v) + 1e-12
    return np.clip((v - m) / s, -6, 6)


def design(S, kn=0.9, sysm=True):
    """columns of the detrending model"""
    A = [bspl(S.t, kn)]
    if sysm and S.sky is not None:
        b = zs(S.sky); A.append(np.c_[b, zs(S.jx), zs(S.jy)])
    return np.hstack(A)


def ridge(A):
    G = A.T @ A
    return 1e-6 * np.diag(np.maximum(np.diag(G), 1e-9))


def fit_out(S, A, use, iters=6, clip=4.0):
    """least squares on cadences 'use' with sigma clipping; returns model everywhere, scatter and kept mask"""
    u = use.copy(); w = 1 / S.e
    for _ in range(iters):
        Au = A[u] * w[u, None]; G = Au.T @ Au + ridge(A); c = np.linalg.solve(G, Au.T @ (S.y[u] * w[u]))
        r = (S.y - A @ c) * w; sg = mad(r[u]); un = use & (np.abs(r) < clip * sg)
        if (un == u).all():
            break
        u = un
    return A @ c, sg, u
