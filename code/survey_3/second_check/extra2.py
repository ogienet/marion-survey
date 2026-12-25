"""the two weak clocks left on 206119924 after the four trusted ones are cut out (2.5497 d, 13.69 d): same statistics as for a line; nothing is saved into the line results"""
import run_sig as rs, pld, pickle
from run_sig import *
from tests import shape,lsearch
from blind import refine
e=206119924; c=3; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,CH[str(e)][str(c)])]; S=[sff_campaign(e,c,CH[str(e)][str(c)])]; cut=CUT[643]
for P0,T00,dh in ((2.5497,2144.424,1.6),(2.5497,2144.424,1.2),(13.69069,2153.799,1.2),(13.69069,2153.799,2.2)):
    dur=dh/24; SETS=dict(PLD=pld.pset(Q,dur,cut),roll=lcset(own,dur,cut),K2SFF=lcset(S,dur,cut)); r=refine(Q,P0,T00,dur,cut); P,T0=(r[1],r[2]) if P0<5 else (P0,T00)
    print(f"#clock {P0} d, window {dh} h; refined P {r[1]:.5f} T0 {r[2]:.3f} z {r[0]:.1f}; used P {P:.5f} T0 {T0:.3f}; P in thruster cycles {P/THRP:.3f}")
    for nm,L in SETS.items():
        a=stats(L,P,T0,dur,800); N=a['N']; er=max(a['err'],a['ferr0']*a['rand_std']) if np.isfinite(a['rand_std']) else a['err']; infl=max(1.0,a['rand_std'],a['err']/a['ferr0']) if np.isfinite(a['rand_std']) else max(1.0,a['err']/a['ferr0'])
        ev=[(cc,k,t,d,u*infl,f) for cc,k,t,d,u,f in clock(L,P,T0)[2]]; g=grp(ev); h=clock_fast(L,P,T0+P/2)[0][0]; dd=np.array([q[3] for q in ev]); uu=np.array([q[4] for q in ev]); od=np.argsort(-dd/uu**2); w1=wmean(dd[od[1:]],uu[od[1:]]); w2=wmean(dd[od[2:]],uu[od[2:]])
        th=Q[0].thr2; nr=np.mean([np.min(np.abs(th-x[2]))<dur/2+CAD/2 for x in ev]); tw=[float(clock_fast(L,P,T0+k*THRP)[0][0]) for k in range(-5,6) if k and abs(k)*THRP>dur+.03 and abs(k)*THRP<P-dur-.03]
        print(f"   {nm:5s} {f0(a['depth0'])}+-{f0(er)} ({a['depth0']/er:.1f}s) n {g['npos']}/{g['n']} deepest other {f0(a['deepest_other'])} rank {a['rankd']}/{a['n_other']} random {a['rand_ge']}/800 odd/even {g['oe']:.1f} ({f0(g['odd'][0])}/{f0(g['even'][0])}) half {h/er:.1f}s without best {f0(w1[0])}+-{f0(w1[1])} two {f0(w2[0])}+-{f0(w2[1])} firing inside {nr:.2f} twins mean {f0(np.mean(tw))} rms {f0(np.std(tw))} highest {f0(max(tw))}",flush=True)
    sh=shape(SETS['PLD'],P,T0,dur); b,v=sh['best'],sh['vee']; print(f"   shape: T {b[1]*24:.1f} h flat {b[2]:.1f} depth {f0(b[4])} z2 {b[0]:.0f}; V z2 {v[0]:.0f}")
# the same search on the turned-over curve and on K2SFF, and with the 2.55 d clock cut out as well
for lab,ct in (('four cut',cut),('four and 2.5497 d cut',cut+[(2.5497,2144.424,.08)])):
    for dh in (1.2,2.0):
        for nm,L in (('PLD',pld.pset(Q,dh/24,ct)),('roll',lcset(own,dh/24,ct)),('K2SFF',lcset(S,dh/24,ct))): a=lsearch(L,dh/24,.45,33.); print(f"   search {lab}, {dh} h, {nm}: strongest z {a['z']:.1f} P {a['P']:.4f} T0 {a['T']:.3f}; strongest brightening {a['anti']:.1f}",flush=True)
