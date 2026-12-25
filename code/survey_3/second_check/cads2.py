"""points around each dip of a list B line (trend and correction taken off, the dip left out of the fit), three curves; hours from the centre; T = thruster firing, x = point left out.  usage: cads2.py no[:halfwidth_h] ..."""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
for a in sys.argv[1:]:
    no=int(a.split(':')[0]); hw=float(a.split(':')[1]) if ':' in a else 7.; e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); ts=TIMES[no]; C,Q,own=curves(e,c,ts=ts); ch=CH[str(e)][str(c)]; S=sff_campaign(e,c,ch); regood(S,ts); o=load_tpf(e,c)
    for i,b in enumerate(R['dips']):
        tc=b[2]; T=max(R['H'],R['shape']['PLD'][i]['T'])/24; cu=[(x[2],T/2+.03) for x in R['dips']]; rp=clean(Q,cu); rr=clean(own,cu); rs_=clean(S,cu); k=np.where(np.abs(o.t-tc)<hw/24)[0]; f=lambda q,r,t:(lambda j:(f"{r[j]*1e6:.0f}"+('' if q.good[j] else 'x')) if abs(q.t[j]-t)<.004 else '-')(int(np.argmin(np.abs(q.t-t))))
        print(f"#{no} dip {i+1} at {tc:.3f} (length {T*24:.1f} h, depth {R['m']['PLD'][i][0]*1e6:.0f})"); print('   h     '+' '.join(f"{(o.t[j]-tc)*24:6.1f}{'T' if o.q[j]&(1048576|524288) else ' '}" for j in k))
        for nm,q,r in (('PLD',Q,rp),('roll',own,rr),('K2SFF',S,rs_)): print(f"   {nm:5s} "+' '.join(f"{f(q,r,o.t[j]):>6s} " for j in k))
