import run_sig as rs, pld, pickle
from run_sig import *
e=249697701; ch=CH[str(e)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,15,ch['15'])]; S=[sff_campaign(e,15,ch['15'])]
for b in json.load(open(f'{B}out/blind_{e}.json')): print({k:(round(v,5) if isinstance(v,float) else v) for k,v in b.items() if k!='wo'})
sets={'PLD':lambda h:pld.pset(Q,h/24),'roll':lambda h:lcset(own,h/24),'K2SFF':lambda h:lcset(S,h/24)}
for P,T0 in ((1.19758,3156.651),(1.19785,3156.648)):
    for h in (0.5,1.0,1.5,2.0,2.6):
        s=f'P {P} box {h} h:'
        for nm,f in sets.items():
            L=f(h); ph=np.r_[np.arange(.10,.41,.02),np.arange(.60,.91,.02)]; al=clock_fast(L,P,T0+ph*P)[0]; er=np.std(al); m=np.mean(al); a=clock_fast(L,P,T0)[0][0]; hh=clock_fast(L,P,T0+P/2+np.arange(-.04,.041,.02))[0]; s+=f" | {nm}: clock {f0(a)} half way {f0(hh[2])} +-{f0(er)} ({a/er:.1f}s, {hh[2]/er:.1f}s; around half way {' '.join(f0(x) for x in hh)}; mean of other phases {f0(m)})"
        print(s,flush=True)
# folded curve at the listed clock over the whole orbit, 24 bins, all three curves
for nm,f in sets.items():
    L=f(1.2); P,T0=1.19785,3156.648; x=np.arange(-.5,.5,1/24); print(nm,'1.2 h box depth by phase:',' '.join(f"{a:+.2f}:{f0(clock_fast(L,P,T0+a*P)[0][0])}" for a in x))
# halves of the campaign
for nm,f in sets.items():
    L=f(2.0); P,T0=1.19785,3156.648; s=nm
    for lab,off in (('clock',0),('half way',P/2)):
        ev=clock(L,P,T0+off)[2]; d=np.array([x[3] for x in ev]); u=np.array([x[4] for x in ev]); n=len(d)//2; s+=f" {lab}: first half {f0(wmean(d[:n],u[:n])[0])}+-{f0(wmean(d[:n],u[:n])[1])} second half {f0(wmean(d[n:],u[n:])[0])}+-{f0(wmean(d[n:],u[n:])[1])} positive {(d>0).sum()}/{len(d)};"
    print(s)
