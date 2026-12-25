"""last blind look: all campaigns together, 1-25 d, everything listed and everything found so far cut out"""
from vl import *
for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
    S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; cut=sigs+extra(e); s=f"{e}"
    for h in (1.6,3.2):
        L=[S.ses('PLD',c,h/24,cut,sigs,cut,.01) for c in S.cs]; Ps,z1,z2,p1,p2=scan(L,h/24,1.0,25.,4,1,os_=2.); u=z1.copy(); o=[]
        for _ in range(3): j=int(np.argmax(u)); o.append((float(Ps[j]),float(p1[j]),float(u[j]))); u[np.abs(Ps/Ps[j]-1)<.002]=0
        s+=f" | {h} h: "+' '.join(f"{a:.4f}(T{b:.2f}):{z:.1f}" for a,b,z in o)+f" bright {z2.max():.1f}"
        if o[0][2]>max(6.6,z2.max()+.5):
            for nm in ('K2SFF','EVEREST'):
                L=[S.ses(nm,c,h/24,cut,sigs,cut,.01) for c in S.cs]; pg,tg=grid(o[0][0],o[0][1],L,.03); d,er,n=clocks(packl(L),pg,tg); s+=f" [{nm} there {np.nanmax(d/er):.1f}]"
    print(s,flush=True)
print('BL2DONE')
