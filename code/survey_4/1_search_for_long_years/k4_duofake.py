# fake planets that cross their star once in each of two K2 campaigns: how often does the search for pairs of single dips find them? one row per fake planet in out/fake_duo.csv
import os,sys,time,numpy as np,pandas as pd,concurrent.futures as cf
B=os.path.abspath('.cache/marion/kep2')+os.sep; sys.path.insert(0,B); import k4_tools as T,k4_duo as DU
KD=None
def init():
    global KD; KD={k:T.K2D(f) for k,f in DU.fold.items()}
def add(p,f): return [(a,dt,n,(res+f(a+np.arange(n)*dt,dt)).astype('f4'),sig) for (a,dt,n,res,sig) in p]
def one(J):
    R=[]
    for (k,e,P,rp,b,u) in J:
        d=KD[k]; Rs,Ms=float(d.st.R[e]),float(d.st.M[e]); a=4.2083*Ms**(1/3)*P**(2/3)/Rs; q=rp*T.RE/Rs; dur=P/np.pi*np.arcsin(min(1.,np.sqrt(max((1+q)**2-b*b,0))/a)); T0=2300.+u*P
        p=T.kdp(d,e,'E'); W=[(c,float(z['tref'].min()),float(z['tref'].max())) for c,j,i in sorted(d.at[e]) for z in [d.f[j]]]; seen=[]
        for n in range(int(np.ceil((2230.-T0)/P)),int(np.floor((3480.-T0)/P))+1):
            tc=T0+n*P; m=0
            for (a0,dt,N,res,sig) in p: t=a0+np.arange(N)*dt; m+=int(((np.abs(t-tc)<dur/2)&(sig>0)).sum())
            if m>=.55*dur/T.DK: seen.append((tc,next((c for c,x,y in W if x-1<tc<y+1),0)))
        row=dict(lst=k,epic=e,P=P,rp=rp,b=b,Rs=Rs,Kp=float(d.st.Kp[e]),durh=dur*24,ntr=len(seen),ncamp=len({c for _,c in seen}),found=0,S1=np.nan,S2=np.nan,s1=np.nan,s2=np.nan)
        if len(seen)==2 and seen[0][1]!=seen[1][1] and dur*24>1.2:
            f=T.fake(P,T0,rp,b,Rs,Ms); ev,be=DU.events(add(p,f)); ps=T.kdp(d,e,'S')
            if ps:
                pS=add(ps,f); _,bs=DU.events(pS); M=[]
                for (tc,c) in seen:
                    x=[v for v in ev if abs(v[0]-tc)<max(dur*.6,.08)]
                    if x: v=max(x,key=lambda v:v[1]); w=DU.at(pS,v[0],v[2],bs); M.append((v,w[0]))
                if len(M)==2: (v,s),(w,z)=M; r=v[3]/w[3]; row.update(S1=v[1],S2=w[1],s1=s,s2=z,found=int(min(v[1],w[1])>=6.5 and min(s,z)>=3.5 and .6<r<1.67 and .45<v[2]/w[2]<2.2))
        R.append(row)
    return R
if __name__=='__main__':
    init(); rng=np.random.default_rng(11); J=[]
    for k,d in KD.items():
        for e in T.multi(d):
            if e in d.st.index:
                for r in range(3): J.append((k,int(e),float(np.exp(rng.uniform(np.log(60),np.log(1000)))),float(np.exp(rng.uniform(np.log(.8),np.log(5)))),float(rng.uniform(0,.9)),float(rng.uniform())))
    rng.shuffle(J); J=[(str(k),int(e),float(P),float(rp),float(b),float(u)) for k,e,P,rp,b,u in J]; print(len(J),'fake planets',flush=True); R=[]; ch=[J[i:i+60] for i in range(0,len(J),60)]
    with cf.ProcessPoolExecutor(6,initializer=init) as ex:
        for r in ex.map(one,ch): R+=r
    pd.DataFrame(R).to_csv(B+'out'+os.sep+'fake_duo.csv',index=False)
