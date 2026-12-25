"""blind search 0.2-0.46 d (below the range of blind.py), listed and found clocks cut out"""
import run_sig as rs, pld, pickle
from run_sig import *
from tests import lsearch
for e in [int(x) for x in LIST.epic.unique()]:
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); f=f'{B}out/blind_{e}.json'; cut=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]+[(b['P'],b['T0'],b['dh']/24) for b in (json.load(open(f)) if os.path.exists(f) else []) if b['z']>7 and b['P']>1]; best=None
    for dh in (0.6,1.0,1.6):
        L=pld.pset(Q,dh/24,cut); a=lsearch(L,dh/24,0.2,0.46); 
        if best is None or a['z']>best['z']: best=dict(a,dh=dh)
    S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in cs]; q=clock_fast(lcset(S,best['dh']/24,cut),best['P'],best['T'])
    print(f"{e}: best 0.2-0.46 d: z {best['z']:.1f} P {best['P']:.5f} T0 {best['T']:.3f} length {best['dh']} h, strongest brightening {best['anti']:.1f}, K2SFF z {float(q[0][0]/q[1][0]):.1f}",flush=True)
