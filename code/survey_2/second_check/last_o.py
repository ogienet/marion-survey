import run_sig as rs, pld, pickle
from run_sig import *
for no,ex in ((530,[(20.20731,2155.532,2.8/24),(9.65866,2144.873,2.8/24)]),(516,[(0.424616,2905.350,1.1/24)]),(514,[(17.96828,1984.948,2.6/24)]),(526,[(4.14088,3075.289,1.3/24)])):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; s=f'#{no} with {[round(x[0],3) for x in ex]} cut out:'
    for nm,L in (('PLD',pld.pset(Q,dur,ex,0.02)),('roll',lcset(own,dur,ex,0.02)),('K2SFF',lcset(S,dur,ex,0.02))):
        d,u,n=clock_fast(L,P,T0); N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); s+=f' {nm} {f0(d[0])}+-{f0(er)} ({d[0]/er:.1f}s, n {n[0]});'
    print(s,flush=True)
