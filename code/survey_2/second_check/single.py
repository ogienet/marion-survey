import run_sig as rs, pld, pickle
from run_sig import *
X={(251329823,18.31722,3279.707,5.5):[(2.50782,3263.916,1.6),(1.5855,3262.246,1.6),(0.88914,3262.762,1.4)],(246414707,30.81085,2913.964,4.0):[(3.9171,2908.299,1.6)],(249712509,26.74348,3177.986,1.7):[(9.10469,3157.729,3.2),(3.44247,3158.144,2.0)],(249712509,12.70686,3163.161,5.5):[(9.10469,3157.729,3.2),(3.44247,3158.144,2.0)]}
for (e,P,T0,dh),cut in X.items():
    c=camps([x for x in LIST.itertuples() if x.epic==e][0])[0]; cu=[(a,b,d/24) for a,b,d in cut]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); S=[sff_campaign(e,c,CH[str(e)][str(c)])]; s=f'{e} P {P}:'
    for nm,L in (('PLD',pld.pset(Q,dh/24,cu)),('K2SFF',lcset(S,dh/24,cu))): s+=f' {nm} '+' '.join(f"{x[2]:.2f}:{f0(x[3])}+-{f0(x[4]*1.2)}" for x in clock(L,P,T0)[2])
    print(s,flush=True)
