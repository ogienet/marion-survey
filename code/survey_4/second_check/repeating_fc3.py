from vl import *
e=211904757; S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; cut=sigs
for h in (1.2,2.0):
    for nm in NAMES:
        L=[S.ses(nm,c,h/24,cut,sigs,cut,.01) for c in S.cs]; Ps,z1,z2,p1,p2=scan(L,h/24,1.0,14.,4,2,os_=2.); u=z1.copy(); o=[]
        for _ in range(6): j=int(np.argmax(u)); o.append(f"{Ps[j]:.4f}:{u[j]:.1f}(T{p1[j]:.2f})"); u[np.abs(Ps/Ps[j]-1)<.002]=0
        print(h,nm,' '.join(o),'| brightenings max %.1f'%z2.max(),flush=True)
for P0 in (2.2226,4.4452,8.8905,1.1113):
    for nm in ('PLD','EVEREST','K2SFF'):
        h=1.6; L=[S.ses(nm,c,h/24,cut,sigs,cut,.01) for c in S.cs]; Ps,z1,z2,p1,p2=scan(L,h/24,P0*.998,P0*1.002,4,2,os_=4.); j=int(np.argmax(z1)); ev=dipsat(L,Ps[j],p1[j]); x=np.array([a[3] for a in ev]); g=np.isfinite(x); w=wm([a[3] for a in ev],[a[4] for a in ev]); print(f"P {Ps[j]:.5f} {nm} z {z1[j]:.1f} depth {f0(w[0])}+-{f0(w[1])} T {p1[j]:.3f} {int((x[g]>0).sum())}/{int(g.sum())}")
