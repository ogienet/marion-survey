"""list D: single points around any time, four curves, trend taken off without the points of the dip; T = firing, x = left out.  usage: cadsd.py epic campaign cutlength_h halfwidth_h t1 [t2 ...]"""
from twod import *
e,c,H,hw=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); ts=[float(x) for x in sys.argv[5:]]; C,Q,own,S,E=curves(e,c,ts=ts); o=load_tpf(e,c); cu=[(t,H/48+.03) for t in ts]; V=[('PLD',Q),('roll',own)]+([('K2SFF',S)] if S else [])+[('EVE',E)]; RR={nm:clean(q,cu) for nm,q in V}
f=lambda q,r,t:(lambda j:(f"{r[j]*1e6:.0f}"+('' if q.good[j] else 'x')) if abs(q.t[j]-t)<.004 else '-')(int(np.argmin(np.abs(q.t-t))))
ap=aperture(o,*CH[str(e)][str(c)]['cen'],103.2); raw=np.nansum(o.f*(ap>0),axis=(1,2)); 
for tc in ts:
    k=np.where(np.abs(o.t-tc)<hw/24)[0]; m=np.nanmedian(raw[k]); print(f"{e} C{c} at {tc:.3f}"); print('   h     '+' '.join(f"{(o.t[j]-tc)*24:6.1f}{'T' if o.q[j]&(1048576|524288) else ' '}" for j in k)); print('   raw   '+' '.join(f"{(raw[j]/m-1)*1e6:6.0f} " for j in k)); print('   flag  '+' '.join(f"{o.q[j]:6d} " for j in k))
    for nm,q in V: print(f"   {nm:5s} "+' '.join(f"{f(q,RR[nm],o.t[j]):>6s} " for j in k))
