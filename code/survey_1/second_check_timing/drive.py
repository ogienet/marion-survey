# Driver: real dips and injected strictly regular dips, both routes.
import sys, time, os
sys.path.insert(0, '/home/claude/skeptic/ttv')
from core import *

FRQ1 = [6.5115, 6.0735, 4.6995, 6.2580, 6.1335, 12.5850, 5.7795, 6.3885, 5.4315, 5.9745, 5.2515, 5.6790, 11.212]     # neighbour's pulsations in system 1 (own analysis)
FRS = FRQ1 + [7.25, 7.49, 6.765, 12.146, 4.2, 8.557]                                                            # synthetic files: same star field, same waves (own periodogram)
ROT2 = [0.7487 * j for j in (1, 2, 3, 4, 5, 6)]                                                                # rotation of the star in system 2 and harmonics
CONF = {1: dict(freqs=FRQ1, harm_mod=False, fq=6.2), 2: dict(freqs=ROT2, harm_mod=True, fq=None), 3: dict(freqs=(), harm_mod=False, fq=None),
        4: dict(freqs=FRS, harm_mod=False, fq=6.2), 5: dict(freqs=FRS, harm_mod=False, fq=6.2)}


def light(k, ft='opt', stray=True):
    return load_syn(k) if k >= 4 else load_real(k, ft, stray)


def prepare(k, route='A', ft='opt', kn=0.6, waves=True, stray=True, thetas=None, verbose=False, secs=None, pad=None):
    c = CONF[k]; pl = SYS[k]['pl']; out = []
    for S in light(k, ft, stray):
        if secs is not None and S.s not in secs:
            continue
        if route == 'A':
            R = RouteA(S, pl, kn=kn, freqs=c['freqs'] if waves else (), harm_mod=c['harm_mod'], **({} if pad is None else dict(pad=pad)))
        else:
            R = RouteB(S, pl, freqs=c['freqs'] if waves else (), harm_mod=c['harm_mod'], fq=c['fq'], theta=None if thetas is None else thetas[S.s], verbose=verbose)
        out.append(R)
    return out


def shapes(k, p, Rs, dscale=1.0, durscale=1.0, u=(U1, U2)):
    P, T0, D, dep = SYS[k]['pl'][p]; cache = {}; out = []
    for R in Rs:
        key = round(R.e * 86400)
        if key not in cache:
            cache[key] = Shape(P, D * durscale, SYS[k]['R'], SYS[k]['M'], dep, R.e, u)
        out.append(cache[key])
    return out


def model_other(k, p, Rs, shifts, depth):
    """model (depth x shape, positive) of the dips of planet p at the given shift (minutes) per sector"""
    P, T0, D, dep = SYS[k]['pl'][p]; sh = shapes(k, p, Rs); out = []
    for R, s in zip(Rs, sh):
        t = R.S.t; ph = phase(t, P, T0); out.append(depth * shp(ph - shifts.get(R.S.s, 0.) / 1440., s))
    return out


def null(k, p, route, N, seed, ft='opt', kn=0.6, waves=True, delta=None, eps=0.015, Rs=None, tmax=240, minfrac=0.0):
    """N strictly regular clocks (random T0, period within eps) put into the light curve away from the real dips.
    returns array (N, sectors, shifts) of lnL and the number of dips per sector"""
    Rs = Rs or prepare(k, route, ft, kn, waves); P, T0, D, dep = SYS[k]['pl'][p]; delta = (delta or dep) * 1e-6; sh = shapes(k, p, Rs)
    if route == 'B':
        for R in Rs:
            R.setdata(R.keep & ~R.real)
    rng = np.random.default_rng(seed); L = np.full((N, len(Rs), len(SH)), np.nan, np.float32); nd = np.zeros((N, len(Rs)), int); t0 = time.time(); eph = np.zeros((N, 2))
    for i in range(N):
        P1 = P * (1 + rng.uniform(-eps, eps)); T1 = T0 + rng.uniform(0, P1); eph[i] = P1, T1
        for j, R in enumerate(Rs):
            ev = R.dips(P1, T1, D, sh[j], delta, inject=0.0, valid=R.use) if route == 'A' else R.dips(P1, T1, D, sh[j], delta, inject=0.0)
            ev = [e for e in ev if e[3] < QMAX]; nd[i, j] = len(ev)
            if ev:
                x = per_sector(ev); L[i, j] = x - x.max()
        if time.time() - t0 > tmax:
            print('stopped at', i + 1); L, nd, eph = L[:i + 1], nd[:i + 1], eph[:i + 1]; break
    return L, nd, np.array([R.S.s for R in Rs]), eph


def real(k, p, route, Rs, delta, other=None, cut=True):
    """dip curves of the real dips; other: list of positive models of the other planet's dips to take out"""
    P, T0, D, dep = SYS[k]['pl'][p]; sh = shapes(k, p, Rs); out = {}
    for j, R in enumerate(Rs):
        if route == 'A':
            ev = R.dips(P, T0, D, sh[j], delta, valid=R.keep, other=None if other is None else other[j])
        else:
            y = R.y if other is None else R.y + other[j]; R.setdata(R.keep, y); ev = R.dips(P, T0, D, sh[j], delta)
        out[R.S.s] = [e for e in ev if e[3] < QMAX] if cut else ev
    return out
