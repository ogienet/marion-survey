"""like-for-like search (periods within x1.6) in the pixel-weighted curve: is the claim above every noise clock?"""
import sys, run_sig as rs
sys.argv,av=[sys.argv[0]],sys.argv[1:]
from halfcheck import *
from range_search import rng_search
for no in [int(x) for x in av]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; me=(P,T0,dur); oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; W=weighted(own,e,ch,[me]+oth,dur); L=lcset(W,dur,oth) if oth else lcset(W,dur); d,er,n=clock_fast(L,P,T0+np.arange(-.03,.0301,.005)); z=np.nanmax(d/er); M=lcset(W,dur,[me]+oth); Ps,(zd,za,p1,p2)=rng_search(M,dur,P/1.6,P*1.6); a=stats(L,P,T0,dur,300)
    print(f"#{no} {e}: weighted claim z {z:.1f} ({a['sig']:.1f}s) | strongest brightening {za.max():.1f} (P {Ps[za.argmax()]:.3f}), strongest other dip {zd.max():.1f} (P {Ps[zd.argmax()]:.3f}) of {len(Ps)} periods",flush=True)
