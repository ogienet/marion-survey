# fake planets with years of 25 to 250 days in the light of the K2 stars seen in several campaigns; one row per fake planet in out/fake_long.csv
import os,sys,time,threading,numpy as np,pandas as pd,concurrent.futures as cf
B=os.path.abspath('.cache/marion/kep2')+os.sep; sys.path.insert(0,B); import k4_tools as T; KM=T.KM; nbs=T.nbs; G=T.KG.Gpu()
DB='DATA_FOLDER/'; fold={'k2':os.path.abspath('.cache/marion/k2/data'),'k2b':DB+'k2b','k2c':DB+'k2c','k2d':DB+'k2d','k2e':DB+'k2e'}
find2=lambda st,**kw: G.search(st,mintr=2.0,**kw)
def go(rounds=2,nthr=8,seed=3,out=B+'out'+os.sep+'fake_long.csv',limit_s=3000):
    KD={k:T.K2D(f) for k,f in fold.items()}; rng=np.random.default_rng(seed); J=[]
    for k,d in KD.items():
        for e in T.multi(d):
            if e in d.st.index:
                for r in range(rounds): J.append((k,e,float(np.exp(rng.uniform(np.log(25),np.log(250)))),float(np.exp(rng.uniform(np.log(.8),np.log(4)))),float(rng.uniform(0,.9)),float(rng.uniform())))
    rng.shuffle(J); print(len(J),'fake planets',flush=True); R=[]; lock=threading.Lock(); t0=time.time(); stop=[False]
    def one(x):
        if stop[0]: return
        k,e,P,rp,b,u=x; k=str(k); e=int(e); P=float(P); rp=float(rp); b=float(b); d=KD[k]; Rs,Ms=float(d.st.R[e]),float(d.st.M[e]); a=4.2083*Ms**(1/3)*P**(2/3)/Rs; q=rp*T.RE/Rs; dur=P/np.pi*np.arcsin(min(1.,np.sqrt(max((1+q)**2-b*b,0))/a)); T0=2300.+float(u)*P; f=T.fake(P,T0,rp,b,Rs,Ms)
        row=dict(lst=k,epic=e,P=P,rp=rp,b=b,Rs=Rs,durh=dur*24,ntr=0,found=0,S=np.nan,S_sff=np.nan,ok=0)
        try:
            p=T.kdp(d,e,'E'); st=KM.Star(p,Rs,Ms)
            if not st.nch or st.ngood<800: return
            c,N,D,ch=nbs.events(*st.a(),KM.DT,P,T0,dur); row['ntr']=int((D>.5*np.max(D)).sum()) if len(D) and np.max(D)>0 else 0
            if row['ntr']>=3:
                st=KM.Star(p,Rs,Ms,inject=f); rec,_,_,_=T.process3(st,find2,pmin=.5,pmax=450.,maxround=8)
                for z in rec:
                    dt=abs((z['T0']-T0+P/2)%P-P/2)
                    if abs(z['P']/P-1)<.004 and dt<.6*dur+.02:
                        S=z['S']/z['beta']; S1=z['S1']/z['beta']; ps=T.kdp(d,e,'S'); qs=KM.Star(ps,Rs,Ms,dmax_re=6.,inject=f).stats(z['P'],z['T0'],z['dur']) if ps else None; T14=24*P/np.pi*np.arcsin(min(1.,(1+z['Rp']*T.RE/Rs)/a)); fd=z['dur']*24/T14
                        row.update(found=1,S=S,S1=S1,S_sff=(qs['S'] if qs else np.nan),ok=int(S>=8 and S1>=4.3 and z['ntr']>=3 and z['chi']<4 and .15<fd<1.8 and z['Rp']<6 and bool(qs) and qs['S']>=3.3)); break
        except Exception as z: row['err']=repr(z)[:80]
        with lock: R.append(row)
        if time.time()-t0>limit_s: stop[0]=True
    with cf.ThreadPoolExecutor(nthr) as ex: list(ex.map(one,J))
    pd.DataFrame(R).to_csv(out,index=False)
if __name__=='__main__': go()
