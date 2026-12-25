"""list B stars: other clocks found by the blind search, measured in three curves"""
import os; os.environ['K2LIST']='out/list_b.csv'
import run_sig as rs, pld, pickle
from run_sig import *
X=[(212081533,3.35584,3262.748,1.2,[]),(211754117,13.79498,3273.003,2.3,[(24.31374,3267.058,.06)]),(211754117,24.31374,3267.058,1.2,[(13.79498,3273.003,.1)]),(211754117,24.79059,3263.988,2.3,[(13.79498,3273.003,.1),(24.31374,3267.058,.06)]),(210708830,5.73919,2231.181,1.7,[(31.5,2251.911,.13)]),(228739306,7.17274,2755.107,2.3,[(25.985,2785.296,.25)]),(212885541,4.88672,3347.718,4.0,[(34.055,3368.713,.17)]),(211399408,36.71044,3264.342,1.2,[]),(211399408,25.06515,3279.557,1.2,[]),(201629650,40.05,1979.54,5.0,[]),(220535987,18.06624,2559.245,2.3,[]),(248789049,19.03612,3074.854,1.2,[(46.675,3077.974,.24)]),(202137680,8.40964,1943.052,.5,[(18.65,1951.857,.19)])]
for e,P,T0,dh,cut in X:
    dur=dh/24; rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; s=f'{e} P {P} T0 {T0} {dh} h ({P/THRP:.2f} cycles):'
    for nm,L in (('PLD',pld.pset(Q,dur,cut or None)),('roll',lcset(own,dur,cut or None)),('K2SFF',lcset(S,dur,cut or None))):
        a=stats(L,P,T0,dur,200); er=max(a['err'],a['ferr0']*a['rand_std'] if np.isfinite(a['rand_std']) else 0); ev=clock(L,P,T0)[2]; g=grp(ev); h=clock_fast(L,P,T0+P/2)[0][0]; w=g['wo']; s+=f"\n   {nm:5s} {f0(a['depth0'])}+-{f0(er)} ({a['depth0']/er:.1f}s; {g['npos']}/{g['n']} positive; without the best {f0(w[0])}+-{f0(w[1])}; deepest other {f0(a['deepest_other'])}; odd/even {g['oe']/max(1,er/a['ferr0']):.1f}s; half way {f0(h)})"
        if g['n']<=8: s+=' singles '+' '.join(f"{x[2]:.2f}:{f0(x[3])}" for x in ev)
    print(s,flush=True)
