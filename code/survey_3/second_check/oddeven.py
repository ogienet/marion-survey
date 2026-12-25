"""every line: single dips one by one in the three curves, and the two alternate sets measured as clocks of twice the period.  usage: oddeven.py no ..."""
import run_sig as rs, pld, pickle
from run_sig import *
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=CUT[no]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; print(f'#{no} {e} P {P} T0 {T0} {r.dur_h} h; thruster cycles {P/THRP:.3f}')
    th=np.sort(np.concatenate([q.thr2 for q in Q]))
    for nm,L in (('PLD',pld.pset(Q,dur,oth or None)),('roll',lcset(own,dur,oth or None)),('K2SFF',lcset(S,dur,oth or None))):
        N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); w=max(1.,er/N['claim'][1]); a=clock_fast(L,2*P,T0); b=clock_fast(L,2*P,T0+P); N2=nullscan(L,2*P,T0,dur); e2=float(np.nanstd(N2['d0'])); ev=clock(L,P,T0)[2]
        print(f"   {nm:5s} all {f0(N['claim'][0])}+-{f0(er)}; set A {f0(a[0][0])}+-{f0(e2)} (n {a[2][0]}), set B {f0(b[0][0])}+-{f0(e2)} (n {b[2][0]}), difference {abs(a[0][0]-b[0][0])/np.hypot(e2,e2):.1f}s | singles "+' '.join(f"{t:.2f}{'*' if len(th) and np.min(np.abs(th-t))<dur/2+CAD/2 else ''}:{f0(d)}+-{f0(u*w)}" for _,k,t,d,u,f in ev[:40]),flush=True)
