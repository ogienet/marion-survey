"""line 901: all five dips of the shorter clock, each by itself, four curves; then the clock itself and its halves and thirds"""
from twod import *
e,c=220709978,8; T5=[2566.066,2581.453,2596.840,2612.227,2627.604]; C,Q,own,S,E=curves(e,c,ts=T5); H=4.2; Lp={h:C['PLD'](h) for h in HH}
for nm in C:
    l=C[nm](H); z,sz,ok=strength(l,T5); v=[]
    for t in T5:
        m=np.abs(l.tc-t)<=.0401; i=int(np.argmax(np.where(m&np.isfinite(z),z,-99))); d=-l.N[i]/l.D[i]; v.append((float(l.tc[i]),d,abs(d/z[i]),z[i]))
    W=np.array([1/x[2]**2 for x in v]); D=np.array([x[1] for x in v]); dm=(D*W).sum()/W.sum(); print(f"{nm:8s} "+' | '.join(f"{a:.3f}: {b*1e6:.0f}+-{s*1e6:.0f} ({zz:.1f}s)" for a,b,s,zz in v)+f" | mean {dm*1e6:.0f}+-{1e6/np.sqrt(W.sum()):.0f} chi2 {((D-dm)**2*W).sum():.1f}/4")
    k=np.arange(5); tt=np.array([x[0] for x in v]); A=np.c_[np.ones(5),k]; w=1/np.array([x[2]/x[1] for x in v]); p=np.linalg.lstsq(A*w[:,None],tt*w,rcond=None)[0]; print(f"         clock T0 {p[0]:.4f} P {p[1]:.4f}, rest (min) "+' '.join(f'{x*1440:.0f}' for x in tt-A@p))
    for lab,P,off in (('half',15.3847/2,15.3847/2),('third',15.3847/3,15.3847/3),('two thirds',15.3847/3,2*15.3847/3),('quarter',15.3847/4,15.3847/4),('3 quarters',15.3847/4,3*15.3847/4)):
        x=[];
        for kk in range(-1,6):
            t=2566.066+kk*15.3847+off; i=int(round((t-l.tc[0])/l.step))
            if 0<=i<len(z) and np.isfinite(z[i]): d=-l.N[i]/l.D[i]; x.append((d,abs(d/z[i])))
        if x: W=[1/a[1]**2 for a in x]; dm=sum(a[0]*b for a,b in zip(x,W))/sum(W); print(f"         at the {lab} of 15.385 d: {dm*1e6:.0f}+-{1e6/np.sqrt(sum(W)):.0f} (n {len(x)})")
l=C['PLD'](H); z,sz,ok=strength(l,T5)
for t in T5: s=shape1(l,t,sz); print(f"shape at {t:.3f}: T {s['T']:.1f} ({s['Tlo']:.1f}-{s['Thi']:.1f}) h flat {s['f']:.1f} depth {s['d']*1e6:.0f} centre {s['tc']:.3f} box {s['zbox']:.1f} V {s['zvee']:.1f} jump {s['zjump']:.1f}")
l=C['K2SFF'](H); z,sz,ok=strength(l,T5)
for t in T5: s=shape1(l,t,sz); print(f"shape K2SFF at {t:.3f}: T {s['T']:.1f} ({s['Tlo']:.1f}-{s['Thi']:.1f}) h flat {s['f']:.1f} depth {s['d']*1e6:.0f} centre {s['tc']:.3f} box {s['zbox']:.1f} V {s['zvee']:.1f} jump {s['zjump']:.1f}")
