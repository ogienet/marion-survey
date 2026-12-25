"""precise clocks of unlisted signals (to be cut out): fine period search over all campaigns with the listed dips masked"""
from vl import *
J=[(211694226,1.918,1.5),(211711685,15.44,3.5),(201542987,19.709,3.0),(201542987,9.854,3.0),(211970147,9.913,1.5),(211754117,13.796,2.7),(211754117,24.318,1.6),(206344313,5.232,1.5),(248604454,9.768,2.2),(211904757,7.713,1.6),(211527112,5.229,2.0),(211828663,21.684,1.6)]
CU={211754117:{13.796:[(24.318,2318.85,2/24)],24.318:[(13.796,2307.46,3.5/24)]}}
for e,P0,h in J:
    S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; cut=[] if e==211828663 else list(sigs); r={}
    for nm in ('PLD','K2SFF'):
        L=[S.ses(nm,c,h/24,cut,sigs,sigs,.01) for c in S.cs]; Ps,z1,z2,p1,p2=scan(L,h/24,P0*.9965,P0*1.0035,2,1,os_=4.); j=int(np.argmax(z1)); P,T=float(Ps[j]),float(p1[j]); s=''
        for l in L:
            ev=dipsat([l],P,T); w=wm([a[3] for a in ev],[a[4] for a in ev]); n=sum(np.isfinite(a[3]) for a in ev); s+=f" C{l.c}: {f0(w[0])}+-{f0(w[1])} n{n}"
        ev=dipsat(L,P,T); print(f"{e} {nm} P {P:.5f} T {T:.3f} z {z1[j]:.1f} (strongest brightening in the same range {z2.max():.1f}) |{s}"+(' | '+' '.join(f"{a[2]:.2f}:{f0(a[3])}+-{f0(a[4])}" for a in ev) if len(ev)<14 else ''),flush=True)
