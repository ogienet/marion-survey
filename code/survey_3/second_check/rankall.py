"""look-elsewhere: for every line, in each of the three curves, the strength of the listed clock against the strongest other dip clock and the strongest brightening clock in a full search at the same dip length (other trusted clocks cut out).  usage: rankall.py epic ..."""
import run_sig as rs, pld, pickle
from run_sig import *
from tests import lsearch
for e in [int(x) for x in sys.argv[1:]]:
    rows=[r for r in LIST.itertuples() if int(r.epic)==e]; cs=camps(rows[0]); ch=CH[str(e)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for r in rows:
        P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=list(CUT[int(r.no)]); span=max(q.t[-1]-q.t[0] for q in Q); hi=min(42.,span/2.05); s=f'#{r.no} {e} P {P}:'
        for nm,f in (('PLD',lambda m:pld.pset(Q,dur,m or None)),('roll',lambda m:lcset(own,dur,m or None)),('K2SFF',lambda m:lcset(S,dur,m or None))):
            L=f(oth); d,u,n=clock_fast(L,P,T0+np.arange(-.03,.0301,.005)); zc=float(np.nanmax(d/u)); M=f(oth+[(P,T0,dur)]); nm_=max(3,2); a=lsearch(M,dur,0.45,hi,nmin=3); full=lsearch(L,dur,0.45,hi,nmin=3); s+=f" {nm} {zc:.1f} (strongest in the search {full['z']:.1f} at {full['P']:.4f}; other dips {a['z']:.1f} at {a['P']:.3f}; brightening {full['anti']:.1f});"
        print(s,flush=True)
