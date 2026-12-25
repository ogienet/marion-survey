"""my pixel-share curves of a star, saved for all later programs"""
import run_sig as rs
from run_sig import *
import pld, pickle, time
from tests import getQ
for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
    T=time.time(); rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; med=float(np.median([s[2] for s in sigs])); Q=getQ(e,rows,cs,sigs,ch,med)
    print(e,' | '.join(f"c{q.c}: r{q.r} dt{q.dt} l{q.l1:g} scatter {q.scat*1e6:.0f} (roll model {ch[str(q.c)]['scat']*1e6:.0f}) n {int(q.good.sum())} clipped {int((~q.good).sum())}" for q in Q),f'{time.time()-T:.0f}s',flush=True)
