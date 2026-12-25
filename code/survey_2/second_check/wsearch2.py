"""blind search over all periods (1-30 d) and times in the best-weight curve: is the claimed clock the strongest dip clock, and how strong is the strongest brightening (pure noise)?"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib
from place2 import EX
from search import full
for no in [int(x) for x in sys.argv[1:]]:
    e=int(LIST[LIST.no==no].epic.iloc[0])
    try:
        with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=40)
        rows=list(LIST[LIST.epic==e].itertuples()); r=[x for x in rows if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows if x.no!=no]+EX.get(e,[]); out,W,L0=ret[no]
        L=lcset(W,dur,oth) if oth else lcset(W,dur); lo=min(1.0,0.8*P); Ps,(zd,za,p1,p2)=full(L,dur,lo=lo); o=np.argsort(-zd); near=np.abs(Ps/P-1)<0.004; top=[]
        for j in o:
            if all(abs(Ps[j]/q[0]-1)>0.004 for q in top): top.append((Ps[j],zd[j]))
            if len(top)>=5: break
        rk=1+sum(1 for q in top if q[1]>zd[near].max()+1e-9)
        c=clock_fast(L,P,T0+np.arange(-.03,.0301,.005)); print(f"#{no} {e} P={P}: claimed clock z {np.nanmax(c[0]/c[1]):.1f}; blind search near it z {zd[near].max():.1f} at P {Ps[near][np.argmax(zd[near])]:.5f} (place in the list {rk}); strongest dips anywhere "+' '.join(f'{a:.4f}:{b:.1f}' for a,b in top)+f" | strongest brightening z {za.max():.1f} (P {Ps[np.argmax(za)]:.3f})",flush=True)
    except Exception as ex:
        import traceback; traceback.print_exc()
