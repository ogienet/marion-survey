# Wide search in the four numbers that matter near a first order resonance: two masses and the combined free eccentricity vector
# Z = (f z_b + g z_c)/sqrt(f^2+g^2); the orthogonal combination is set to zero (it hardly changes the times).
from mcdyn import *
F_, G_ = -2.840432, 3.283257
N_ = np.hypot(F_, G_)


def full4(p):
    """p = ln mb, ln mc, Zk, Zh"""
    return np.r_[np.exp(p[0]), np.exp(p[1]), p[2] * F_ / N_, p[3] * F_ / N_, p[2] * G_ / N_, p[3] * G_ / N_]


def wide(D, N=3000, seed=1, tmax=60, sm=(0.5, 15.), sz=0.05, top=12, nfev=14, tpol=60, verbose=True, prior=0.05):
    rng = np.random.default_rng(seed); t0 = time.time(); out = []
    while len(out) < N and time.time() - t0 < tmax:
        r = sz * np.sqrt(rng.random()); a = rng.uniform(0, 2 * np.pi); p = np.r_[rng.uniform(np.log(sm[0]), np.log(sm[1]), 2), r * np.cos(a), r * np.sin(a)]
        x = resid(D, full4(p)); out.append(((x**2).sum(), p))
    out.sort(key=lambda z: z[0]); n1 = len(out); fin = []; t1 = time.time()

    def fn(p):
        return np.r_[resid(D, full4(np.r_[np.clip(p[:2], -3, 4), p[2:]])), p[2:] / prior]
    for c, p in out[:top]:
        if any(np.abs(p - q[2]).max() < 1e-3 for q in fin):
            continue
        s = least_squares(fn, p, x_scale=[.3, .3, .01, .01], diff_step=[.01, .01, .01, .01], max_nfev=nfev); r = resid(D, full4(s.x)); fin.append(((s.fun**2).sum(), (r**2).sum(), s.x))
        if time.time() - t1 > tpol:
            break
    fin.sort(key=lambda z: z[0])
    if verbose:
        print('  %d starts (%.0f s), best start %.1f; polished: ' % (n1, t1 - t0, out[0][0]) + ' | '.join('%.1f (mb %.2f mc %.2f Z %+.3f %+.3f)' % (c, np.exp(p[0]), np.exp(p[1]), p[2], p[3]) for a, c, p in fin[:6]), flush=True)
    return fin


def resid_fast(D, q, it=3, dt=0.4):
    try:
        a, b, st = ttv_model(D, q, it=it, dt=dt)
    except Exception:
        return 1e6
    c = 0.
    for p, t in (('b', a), ('c', b)):
        s = D.sector_mean(D.shifts(t, p), p); m, e, tt, ss = D.g[p]
        if not np.isfinite(s).all():
            return 1e6
        x = (tt - tt.mean()) / 1000; A = np.c_[np.ones(len(x)), x]; k = np.linalg.lstsq(A / e[:, None], (m - s) / e, rcond=None)[0]; c += (((m - s - A @ k) / e)**2).sum()
    return c


def dense(D, tag, zmax=0.024, dz=0.0022, m1=None, m2=None, tmax=270, seed=0):
    """grid in the free eccentricity vector (hexagon-like jitter) times a mass grid; resumable through a file"""
    f = OUT + 'dense_%s.npz' % tag; m1 = np.exp(np.linspace(np.log(0.7), np.log(9), 7)) if m1 is None else m1; m2 = np.exp(np.linspace(np.log(1.5), np.log(14), 7)) if m2 is None else m2
    g = np.arange(-zmax, zmax + 1e-9, dz); pts = np.array([(np.log(a), np.log(b), x, y) for a in m1 for b in m2 for x in g for y in g if np.hypot(x, y) <= zmax]); rng = np.random.default_rng(seed); pts = pts[rng.permutation(len(pts))]
    pts = pts + rng.uniform(-.5, .5, pts.shape) * np.array([np.log(m1[1] / m1[0]), np.log(m2[1] / m2[0]), dz, dz])
    if os.path.exists(f):
        z = np.load(f); done = z['c']; k0 = len(done); cs = list(done)
    else:
        k0 = 0; cs = []
    t0 = time.time(); k = k0
    while k < len(pts) and time.time() - t0 < tmax:
        cs.append(resid_fast(D, full4(pts[k]))); k += 1
    np.savez(f, c=np.array(cs), p=pts[:len(cs)], n=len(pts)); print('dense %s: %d of %d done' % (tag, len(cs), len(pts)), 'best', np.round(np.sort(cs)[:6], 1), flush=True); return np.array(cs), pts[:len(cs)], len(pts)


def polish4(D, starts, prior=0.05, nfev=16, tmax=120, verbose=True):
    fin = []; t0 = time.time()

    def fn(p):
        return np.r_[resid(D, full4(np.r_[np.clip(p[:2], -3, 4), p[2:]])), p[2:] / prior]
    for p in starts:
        s = least_squares(fn, p, x_scale=[.3, .3, .003, .003], diff_step=[.01, .01, .01, .01], max_nfev=nfev); r = resid(D, full4(s.x)); fin.append(((s.fun**2).sum(), (r**2).sum(), s.x))
        if time.time() - t0 > tmax:
            break
    fin.sort(key=lambda z: z[0]); u = []
    for z in fin:
        if not any(np.abs(z[2][:2] - w[2][:2]).max() < 0.03 and np.abs(z[2][2:] - w[2][2:]).max() < 5e-4 for w in u):
            u.append(z)
    if verbose:
        for a, c, p in u[:10]:
            print('   chi2 %.1f mb %.2f mc %.2f Z %+.4f %+.4f' % (c, np.exp(p[0]), np.exp(p[1]), p[2], p[3]))
        sys.stdout.flush()
    return u
