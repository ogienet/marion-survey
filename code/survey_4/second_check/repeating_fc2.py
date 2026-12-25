"""further unlisted clocks once everything known is cut out"""
from vl import *
for e,P0,h,ex in ((206344313,2.458,1.3,[(7.314,)]),(211904757,7.703,1.6,[]),(211904757,0,2.5,[]),(211694226,0,1.6,[])):
    S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e) if int(x.no)!=968]; cut=sigs+extra(e)
    if P0:
        for nm in NAMES:
            L=[S.ses(nm,c,h/24,cut,sigs,cut,.01) for c in S.cs]
            if any(l is None for l in L): continue
            Ps,z1,z2,p1,p2=scan(L,h/24,P0*.997,P0*1.003,3,1,os_=4.); j=int(np.argmax(z1)); Pf,T=float(Ps[j]),float(p1[j]); Pa,za,zb,_,_=scan(L,h/24,max(1.,.6*P0),1.6*P0,3,1,os_=2.); ev=dipsat(L,Pf,T); x=np.array([a[3] for a in ev]); g=np.isfinite(x)
            print(f"{e} {nm} P {Pf:.4f} T {T:.3f} z {z1[j]:.1f}; in the range {.6*P0:.1f}-{1.6*P0:.1f} d strongest dips {za.max():.1f} at {Pa[int(np.argmax(za))]:.4f}, brightenings {zb.max():.1f}; {int((x[g]>0).sum())}/{int(g.sum())} positive; "+' '.join(f"C{l.c}:{f0(wm([a[3] for a in dipsat([l],Pf,T)],[a[4] for a in dipsat([l],Pf,T)])[0])}+-{f0(wm([a[3] for a in dipsat([l],Pf,T)],[a[4] for a in dipsat([l],Pf,T)])[1])}" for l in L),flush=True)
