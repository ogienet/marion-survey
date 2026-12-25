# Marion Survey, K2 / Kepler lane: search one star. numpy + the small C library k2c only.
import ctypes, os, sys, numpy as np
_H = os.path.dirname(os.path.abspath(__file__))
_names = [os.environ.get('K2C_LIB', ''), os.path.join(_H, 'k2c.dll' if os.name == 'nt' else 'k2c.so')]
L = ctypes.CDLL(next(p for p in _names if p and os.path.exists(p)))
fp, dp, ip = (ctypes.POINTER(t) for t in (ctypes.c_float, ctypes.c_double, ctypes.c_int)); cf, cd, ci = ctypes.c_float, ctypes.c_double, ctypes.c_int
L.ses.argtypes = [ci, dp, fp, fp, cf, cf, fp, fp]; L.ses.restype = cf
L.events.argtypes = [ci, dp, fp, fp, cd, cd, cf, cf, ci, ip, dp, dp, ip]
L.refine.argtypes = [ci, dp, fp, fp, ci, dp, ci, dp, cf, cf, fp]; L.refine.restype = None
L.ffa_search.argtypes = [ci, fp, fp, cd, cd, cd, cd, cd, ci, fp, ci, fp, fp, ci, cd, cd, cf, fp, dp, dp, fp, fp]
EXP = 0.0204335981; REARTH = 0.0091577
P_ = lambda a, t: a.ctypes.data_as(t)
def rho_R1(R, M, k=0.06): return R*(1+k)/(4.2083*M**(1/3.))
def T14(P, R1): return P/np.pi*np.arcsin(np.minimum(1, R1*P**(-2/3.)))
class LCurve:
    """flattened light curve: t = BJD-2454833 (d), r = relative flux, w = 1/sigma^2"""
    def __init__(s, t, r, w, R, M, dmax_re=3.0, exp=EXP):
        g = (w > 0) & np.isfinite(t) & np.isfinite(r); t = t[g].astype('f8'); r = r[g].astype('f8'); w = w[g].astype('f8'); o = np.argsort(t, kind='stable'); t, r, w = t[o], r[o], w[o]
        s.R, s.M, s.R1, s.exp = R, M, rho_R1(R, M), exp; D = (dmax_re*REARTH/R)**2; bad = r < -(D+4/np.sqrt(w)); t, r, w = t[~bad], r[~bad], w[~bad]; s.nclip = int(bad.sum())
        r = r-np.sum(r*w)/w.sum(); s.tref = float(np.floor(t[0])); s.t = np.ascontiguousarray(t-s.tref, 'f8'); s.w = w; s.num = np.ascontiguousarray(r*w, 'f4'); s.den = np.ascontiguousarray(w, 'f4'); s.n = len(t); s.Tb = max(float(t[-1]-t[0]), 20.)
        s.rd = np.geomspace(0.015, 0.25, 10).astype('f4'); s.rv = np.ones(10, 'f4'); b = np.zeros(s.n, 'f4'); q = np.zeros(s.n, 'f4')
        for i, d in enumerate(s.rd): s.rv[i] = max(1.0, L.ses(s.n, P_(s.t, dp), P_(s.num, fp), P_(s.den, fp), float(d), exp, P_(b, fp), P_(q, fp)))
    def rn(s, d): return float(np.interp(np.log(d), np.log(s.rd), s.rv))
    def ffa(s, pmin, pmax, ban, fd=(0.55, 0.95), ngrp=2500, mincov=0.25):
        fd = np.array(fd, 'f4'); gS = np.zeros(ngrp, 'f4'); gP = np.zeros(ngrp); gT = np.zeros(ngrp); gW = np.zeros(ngrp, 'f4'); gD = np.zeros(ngrp, 'f4')
        for a, b, mn in ban:
            a = max(a, pmin); b = min(b, pmax)
            if b <= a: continue
            dt = mn/1440.; i = (s.t/dt).astype(np.int64); N = int(i.max())+1; num = np.bincount(i, s.num, N).astype('f4'); den = np.bincount(i, s.den, N).astype('f4')
            L.ffa_search(N, P_(num, fp), P_(den, fp), dt, a, b, s.R1, s.exp, len(fd), P_(fd, fp), len(s.rd), P_(s.rd, fp), P_(s.rv, fp), ngrp, pmin, pmax, mincov, P_(gS, fp), P_(gP, dp), P_(gT, dp), P_(gW, fp), P_(gD, fp))
        return np.sqrt(gS), gP, gT, gW
    def events(s, P, T0, du):
        m = int(s.t[-1]/P)+4; c = np.zeros(m, 'i4'); N = np.zeros(m); D = np.zeros(m); k = np.zeros(m, 'i4'); n = L.events(s.n, P_(s.t, dp), P_(s.num, fp), P_(s.den, fp), P, T0, du, s.exp, m, P_(c, ip), P_(N, dp), P_(D, dp), P_(k, ip)); return c[:n], N[:n], D[:n]
    def grid(s, Pg, Tg, d):
        Pg = np.ascontiguousarray(Pg, 'f8'); Tg = np.ascontiguousarray(Tg, 'f8'); o = np.zeros(len(Pg)*len(Tg), 'f4'); L.refine(s.n, P_(s.t, dp), P_(s.num, fp), P_(s.den, fp), len(Pg), P_(Pg, dp), len(Tg), P_(Tg, dp), d, s.exp, P_(o, fp)); return o/s.rn(d)
    def refine(s, P, T0, du, nit=2, durs=(0.7, 1.0, 1.4)):
        best = (0, P, T0, du); dP = 0.6*(du+0.01)*P/s.Tb
        for it in range(nit+1):
            for d in (best[3]*np.array(durs) if it else [du]):
                d = float(np.clip(d, 0.01, 0.35)); Pg = best[1]+np.linspace(-1.5, 1.5, 21)*dP/(3**it); Tg = best[2]+np.linspace(-0.7, 0.7, 15)*(du+0.01)/(2.2**it); o = s.grid(Pg, Tg, d); j = int(o.argmax())
                if o[j] > best[0]: best = (float(o[j]), float(Pg[j//len(Tg)]), float(Tg[j % len(Tg)]), d)
        return best
    def stats(s, P, T0, du):
        c, N, D = s.events(P, T0, du)
        if not len(D): return None
        rn = s.rn(du); N0, D0 = N.sum(), D.sum(); g = D > 0.3*np.quantile(D, 0.8); dep = -N0/D0; es = -N/np.sqrt(D)/rn; nt = int(g.sum()); d = -N[g]/D[g]; v = rn**2/D[g]; chi = float(np.sum((d-dep)**2/v)/max(nt-1, 1)); chf = float(np.sum((d-dep)**2/(v+(0.15*dep)**2))/max(nt-1, 1)); j = int(np.argmax(es))
        def two(a, b):
            if D[a].sum() <= 0 or D[b].sum() <= 0: return np.nan
            return float(abs(N[a].sum()/D[a].sum()-N[b].sum()/D[b].sum())/(rn*np.sqrt(1/D[a].sum()+1/D[b].sum())))
        c2, N2, D2 = s.events(P, T0+P/2, du); S2 = float(-N2.sum()/np.sqrt(D2.sum())/rn) if len(D2) and D2.sum() > 0 else 0.; h = np.cumsum(D) <= 0.5*D0
        return dict(S=float(-N0/np.sqrt(D0)/rn), depth=float(dep), rn=float(rn), ntr=nt, npos=int((es[g] > 0).sum()), chi=chi, chf=chf, S1=float(-(N0-N[j])/np.sqrt(max(D0-D[j], 1e-30))/rn), fmax=float(es.max()**2/np.sum(es**2)), oe=two(c % 2 == 1, c % 2 == 0), hh=two(h, ~h), S2=S2)
    def mask(s, P, T0, du): ph = (s.t-T0+P/2) % P-P/2; m = np.abs(ph) < 0.65*du+0.6*s.exp; s.num[m] = 0; s.den[m] = 0
def peaks(gS, gP, n, sep=0.006, smin=0.):
    out = []
    for i in np.argsort(-gS):
        if gS[i] <= smin: break
        if all(abs(np.log(gP[i]/gP[j])) > sep for j in out): out.append(i)
        if len(out) >= n: break
    return out
def score(x):
    n = x['ntr']; return 0. if n < 2 else min(x['S'], x['S1']*np.sqrt(n/(n-1.)))/np.sqrt(max(1., x['chf']/1.6))
def uniq(A, P, T0, du):
    n = int(np.clip(np.ceil(P/max(du+A.exp, 0.02)*2.5), 12, 1500)); o = A.grid(np.array([P]), T0+np.arange(n)*P/n, float(du)); ph = np.arange(n)*P/n; ph = np.minimum(ph, P-ph); m = ph > 1.1*du+1.1*A.exp
    return (float(o[m].max()), float(-o[m].min())) if m.sum() > 2 else (0., 0.)
def dewave(A, P, K=8):
    g = A.den > 0; t = A.t[g]; r = A.num[g]/A.den[g]; w = A.den[g].astype('f8'); x = 2*(t-t[0])/max(t[-1]-t[0], 1e-3)-1; K = int(min(K, max(1, np.floor(P/0.055)))); B = []
    for k in range(1, K+1): c, z = np.cos(2*np.pi*k*t/P), np.sin(2*np.pi*k*t/P); B += [c, z, c*x, z*x, c*x*x, z*x*x]
    B = np.array(B).T; m = np.ones(len(r), bool)
    for it in range(3): b = B[m]*w[m][:, None]; c = np.linalg.solve(b.T@B[m]+np.eye(B.shape[1])*1e-6*w.sum(), b.T@r[m]); d = r-B@c; z = d*np.sqrt(w); m = (z > -3.5) & (z < 4)
    A.num[g] = (d*w).astype('f4')
def reach(A, rp=1.5, P=1.0):
    d = 0.75*float(T14(P, A.R1)); x = np.linspace(-0.1, 0.1, 401); f = np.clip((0.5*(d+A.exp)-np.abs(x))/min(d, A.exp), 0, 1)*min(1., d/A.exp); return float((rp*REARTH/A.R)**2*np.sqrt(A.den.sum()*np.sum(f**2)*(x[1]-x[0])/P)/A.rn(d))
BANDS = {'k2': ((0.4, 2.0, 10.), (2.0, 8.0, 19.6), (8.0, 60., 29.42)), 'kep': ((0.4, 2.0, 10.), (2.0, 8.0, 14.71), (8.0, 80., 29.42))}
def star(E, S, R, M, kind='k2', smin=5.5, npk=20, niter=7, pmin=0.4, pmax=42., mintr=3):
    """E, S: lists of (campaign, t, r, w) for the two light-curve versions. returns (info, signals)"""
    prim, oth, src = (E, S, 'E') if len(E) >= 1 and len(E) >= 0.5*len(S) else (S, E, 'S')
    if not prim: return None, []
    mk = lambda p: LCurve(np.concatenate([x[1] for x in p]), np.concatenate([x[2] for x in p]), np.concatenate([x[3] for x in p]), R, M)
    A = mk(prim); B = mk(oth) if oth else None; span = max(float(x[1][x[3] > 0].max()-x[1][x[3] > 0].min()) for x in prim); camps = '/'.join(str(x[0]) for x in prim); info = dict(camps=camps, src=src, n=A.n, sig=float(1/np.sqrt(np.median(A.w))), rn1=float(A.rv[2]), rn3=float(A.rv[6]), Tb=A.Tb, snr15=reach(A), nclip=A.nclip); res = []
    if info['snr15'] < 6: return info, res
    parts = [(x[0], float(x[1][x[3] > 0].min()), float(x[1][x[3] > 0].max())) for x in prim]
    def keep(x, kd, it):
        u = uniq(A, x['P'], x['T0']-A.tref, x['dur']); x.update(it=it, kind=kd, S3=u[0], Sup=u[1], oS=np.nan, dr=np.nan)
        if B is not None:
            best = None
            for d in np.arange(-1, 1.01, 0.5)*0.012:
                y = B.stats(x['P'], x['T0']-B.tref+d, x['dur'])
                if y and (best is None or y['S'] > best['S']): best = y
            if best: x.update(oS=best['S'], dr=best['depth']/x['depth'] if x['depth'] else np.nan, oS1=best['S1'], on=best['ntr'])
        if len(parts) > 1:
            c, N, D = A.events(x['P'], x['T0']-A.tref, x['dur']); tc = x['T0']+c*x['P']; rn = A.rn(x['dur']); x['per'] = ' '.join('%s:%.1f' % (p, -N[m].sum()/np.sqrt(D[m].sum())/rn) for p, a, b in parts for m in [(tc > a-.2) & (tc < b+.2)] if m.any() and D[m].sum() > 0)
        res.append(x)
    it = junk = ntwo = nw = 0; pm = min(pmax, span/1.9) if len(prim) == 1 and kind == 'k2' else pmax
    maxjunk = 12 if len(prim) == 1 else 8
    while it < niter and junk < maxjunk:
        g = A.ffa(pmin, pm, BANDS[kind]); info.setdefault('top', float(g[0].max())); C = []
        for i in peaks(g[0], g[1], npk, smin=smin-0.9):
            b = A.refine(g[1][i], g[2][i], float(g[3][i])); x = A.stats(b[1], b[2], b[3])
            if x is None: continue
            x['sc'] = score(x); x.update(P=b[1], T0=b[2]+A.tref, dur=b[3]); C.append(x)
        if not C: break
        x = max(C, key=lambda q: q['S']); good = [q for q in C if q['ntr'] >= mintr]; best = max(good, key=lambda q: q['sc']) if good else None
        if best is not None and best['P'] < 3.2 and best['ntr'] >= 12 and best['sc'] >= smin and nw < 4:
            u = uniq(A, best['P'], best['T0']-A.tref, best['dur'])
            if u[0] > 0.72*best['S'] or u[1] > 0.8*best['S']: dewave(A, best['P']); nw += 1; info['rotP'] = best['P']; continue
        t2 = [q for q in C if q['ntr'] == 2 and q['chf'] < 5 and q['S1'] > 4.0]; two = max(t2, key=lambda q: q['S']) if t2 else None; bs = best['sc'] if best is not None else 0.
        if two is not None and two['S'] >= 7.5 and two['S'] >= 0.6*x['S'] and two['S'] > bs+1.0 and ntwo < 4:
            keep(two, 'two', it); ntwo += 1; A.mask(two['P'], two['T0']-A.tref, two['dur']); continue
        if x['S'] > 6.5 and (bs < smin or best['S'] < 0.6*x['S'] or best['chf'] > 6):
            c, N, D = A.events(x['P'], x['T0']-A.tref, x['dur']); es = -N/np.sqrt(D)/A.rn(x['dur']); j = int(np.argmax(es))
            if es[j] > 4.5:
                t0 = x['T0']-A.tref+c[j]*x['P']; junk += 1; m = np.abs(A.t-t0) < 0.65*x['dur']+0.6*A.exp; bes = np.nan
                if B is not None: q = np.abs(B.t+B.tref-t0-A.tref) < 0.4*x['dur']+0.35*A.exp; bes = float(-B.num[q].sum()/np.sqrt(max(B.den[q].sum(), 1e-30))) if q.any() else np.nan
                info.setdefault('dips', []).append((t0+A.tref, float(es[j]), float(-N[j]/D[j]), x['dur'], bes)); A.num[m] = 0; A.den[m] = 0
                if (A.den > 0).sum() < 300: break
                continue
        if best is None or bs < smin: break
        keep(best, 'multi', it); it += 1
        if bs < 6.3: break
        A.mask(best['P'], best['T0']-A.tref, best['dur'])
        if (A.den > 0).sum() < 300: break
    info['junk'] = junk; return info, res
