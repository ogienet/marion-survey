"""points around any time of a list B star, three curves (trend taken off without the points inside the given length).  usage: cads3.py epic campaign length_h halfwidth_h t1 [t2 ...]"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
e,c,H,hw=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); ts=[float(x) for x in sys.argv[5:]]; C,Q,own=curves(e,c,ts=ts); ch=CH[str(e)][str(c)]; S=sff_campaign(e,c,ch); regood(S,ts); o=load_tpf(e,c); cu=[(t,H/48+.03) for t in ts]; rp,rr,rs_=clean(Q,cu),clean(own,cu),clean(S,cu); f=lambda q,r,t:(lambda j:(f"{r[j]*1e6:.0f}"+('' if q.good[j] else 'x')) if abs(q.t[j]-t)<.004 else '-')(int(np.argmin(np.abs(q.t-t))))
from share2 import pool
for tc in ts:
    k=np.where(np.abs(o.t-tc)<hw/24)[0]; s=[]
    for nm in ('PLD','roll','K2SFF'):
        l=C[nm](H,[]); z,sg,ok=strength(l,ts); i=int(round((tc-l.tc[0])/l.step)); w=slice(max(0,i-4),i+5); j=w.start+int(np.nanargmax(np.where(np.isfinite(z[w]),z[w],-9))); s.append(f"{nm} {-l.N[j]/l.D[j]*1e6:.0f} ({z[j]:.1f}s at {l.tc[j]:.3f})")
    v=[]
    for a,q in pool(c):
        if a==e: continue
        l=pld.pset([q],H/24)[0]; z,sg,ok=strength(l,()); i=int(round((tc-l.tc[0])/l.step)); v.append(z[i] if 0<=i<len(z) else np.nan)
    print(f"{e} at {tc:.3f}, {H} h: "+', '.join(s)+' | other stars '+' '.join(f'{x:+.1f}' for x in v)); print('   h     '+' '.join(f"{(o.t[j]-tc)*24:6.1f}{'T' if o.q[j]&(1048576|524288) else ' '}" for j in k))
    for nm,q,r in (('PLD',Q,rp),('roll',own,rr),('K2SFF',S,rs_)): print(f"   {nm:5s} "+' '.join(f"{f(q,r,o.t[j]):>6s} " for j in k))
