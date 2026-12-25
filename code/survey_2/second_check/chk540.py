import run_sig as rs, pld, pickle
from run_sig import *
e=212065078; ch=CH[str(e)]; rows=list(LIST[LIST.epic==e].itertuples()); P,T0=1.62921,2307.151; oth=[(3.64905,2308.771,1.1/24)]
Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,ch[str(c)]) for c in (5,18)]; S=[sff_campaign(e,c,ch[str(c)]) for c in (5,18)]
for dh in (1.1,1.6):
    for nm,f in (('PLD',lambda:pld.pset(Q,dh/24,oth)),('roll',lambda:lcset(own,dh/24,oth)),('K2SFF',lambda:lcset(S,dh/24,oth))):
        L=f(); s=f'#540 {nm:5s} box {dh} h:'
        for lab,X in (('both',L),('C5',L[:1]),('C18',L[1:])):
            ph=np.r_[np.arange(.07,.44,.02),np.arange(.56,.94,.02)]; al=clock_fast(X,P,T0+ph*P)[0]; er=np.std(al); a=clock_fast(X,P,T0)[0][0]; b=clock_fast(X,P,T0+P/2)[0][0]; s+=f"  {lab}: at the clock {f0(a)}, half way {f0(b)}, +-{f0(er)} ({a/er:.1f}s, {b/er:.1f}s; difference {(a-b)/er/np.sqrt(2):.1f}s)"
        print(s,flush=True)
