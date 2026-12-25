# Posterior of masses and eccentricities for two bodies pulling on each other (coplanar, edge-on), ensemble sampler (affine invariant stretch move).
# Data: per-sector mean shifts with calibrated errors; the free epoch and mean period of each planet are profiled out linearly.
from fitdyn import *


def logp(D, x, se):
    """x = ln mb, ln mc, kb, hb, kc, hc ; flat prior in mass (0.05-60 Earth), Gaussian se per eccentricity component"""
    if not (-3. < x[0] < 4.1 and -3. < x[1] < 4.1) or np.abs(x[2:]).max() > 0.3:
        return -np.inf, None
    q = np.r_[np.exp(x[:2]), x[2:]]
    r = resid(D, q); c = (r**2).sum()
    return -0.5 * c - 0.5 * (x[2:]**2).sum() / se**2 + x[0] + x[1], c


def ensemble(D, x0, se, tag, tmax=240, nw=26, seed=0, resume=True):
    f = OUT + 'chain_%s.npz' % tag; rng = np.random.default_rng(seed + int(time.time()) % 100000); t0 = time.time()
    if resume and os.path.exists(f):
        z = np.load(f); X = z['X'][-1]; L = z['L'][-1]; C = z['C'][-1]; hX, hL, hC = list(z['X']), list(z['L']), list(z['C'])
    else:
        X = []; L = []; C = []
        while len(X) < nw:
            y = x0 + rng.normal(0, 1, 6) * np.array([.1, .1, .003, .003, .003, .003]); l, c = logp(D, y, se)
            if np.isfinite(l) and l > -200:
                X.append(y); L.append(l); C.append(c)
        X, L, C = np.array(X), np.array(L), np.array(C); hX, hL, hC = [], [], []
    n = len(X); acc = 0; tot = 0; a = 2.0
    while time.time() - t0 < tmax:
        for half in (0, 1):
            I = np.arange(n)[half::2]; J = np.arange(n)[1 - half::2]
            for i in I:
                j = rng.choice(J)
                if rng.random() < 0.7:
                    z_ = ((a - 1) * rng.random() + 1)**2 / a; y = X[j] + z_ * (X[i] - X[j]); lz = 5 * np.log(z_)
                else:                                   # differential evolution move
                    j2 = rng.choice(J)
                    while j2 == j:
                        j2 = rng.choice(J)
                    y = X[i] + (0.6 if rng.random() < .8 else 1.0) * (X[j] - X[j2]) + rng.normal(0, 1e-5, 6); lz = 0.
                l, c = logp(D, y, se); tot += 1
                if np.log(rng.random()) < lz + l - L[i]:
                    X[i], L[i], C[i] = y, l, c; acc += 1
        hX.append(X.copy()); hL.append(L.copy()); hC.append(C.copy())
    np.savez(f, X=np.array(hX), L=np.array(hL), C=np.array(hC)); print('chain %s: %d steps x %d walkers, acceptance %.2f' % (tag, len(hX), n, acc / max(1, tot)), flush=True); return np.array(hX), np.array(hL), np.array(hC)


def report(X, L, C, burn=0.4, M=None):
    k = int(len(X) * burn); Y = X[k:].reshape(-1, 6); c = C[k:].ravel(); q = lambda v: '%.2f (+%.2f -%.2f)' % (np.median(v), np.percentile(v, 84.13) - np.median(v), np.median(v) - np.percentile(v, 15.87))
    mb, mc = np.exp(Y[:, 0]), np.exp(Y[:, 1]); f, g = -2.840432, 3.283257; Z = (f * Y[:, 2] + g * Y[:, 4]) / np.hypot(f, g), (f * Y[:, 3] + g * Y[:, 5]) / np.hypot(f, g)
    print('  mb', q(mb), 'mc', q(mc), 'mb/mc', q(mb / mc), '| best chi2 %.1f, median chi2 %.1f' % (C.min(), np.median(c)), '| free e: k %s h %s' % (q(Z[0]), q(Z[1])), '| eb %s ec %s' % (q(np.hypot(Y[:, 2], Y[:, 3])), q(np.hypot(Y[:, 4], Y[:, 5]))), '| 95%% ranges mb %.2f-%.2f mc %.2f-%.2f' % (*np.percentile(mb, [2.5, 97.5]), *np.percentile(mc, [2.5, 97.5])), flush=True)
    b = C.argmin(); i, j = np.unravel_index(b, C.shape); return X[i, j]
