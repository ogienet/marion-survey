import run_sig as rs, prf2, place2, pld, pickle
from run_sig import *
from blind import refine
from spec1 import star,tmax
e=246131569; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); cut=[(20.80341,2920.755,3.2/24)]; b=refine(Q,0.42465,2905.36,1/24,cut); z,P,T0,dh,d,n=b; ch=CH[str(e)]; own=[own_campaign(e,12,ch['12'])]; S=[sff_campaign(e,12,ch['12'])]; print('best',b,'longest transit %.2f h'%tmax(P,star(e,12)),'thruster cycles %.3f'%(P/THRP))
for nm,f in (('PLD',lambda h:pld.pset(Q,h/24,cut)),('roll',lambda h:lcset(own,h/24,cut)),('K2SFF',lambda h:lcset(S,h/24,cut))):
    s=nm
    for h in (0.6,1.0,1.5,2.0,3.0,4.0):
        L=f(h); a=clock_fast(L,P,T0); x=exact(L,P,T0,h/24); s+=f" {h}h:{f0(a[0][0])}(z{a[0][0]/a[1][0]:.1f})"
    L=f(1.0); ph=np.arange(.15,.86,.05); al=clock_fast(L,P,T0+ph*P)[0]; o=clock_fast(L,2*P,T0); q=clock_fast(L,2*P,T0+P); s+=f" | other phases rms {f0(np.std(al))} highest {f0(al.max())} | odd/even {f0(o[0][0])}/{f0(q[0][0])}"; print(s,flush=True)
for m in (rs,prf2,place2): m.LIST=pd.concat([m.LIST,pd.DataFrame([dict(no=916,epic=e,campaigns='12',period_d=P,t0_bkjd=T0,dur_h=1.0)])],ignore_index=True)
prf2.go(916,nn=300,save=False)
