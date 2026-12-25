import sys,time,ctypes,numpy as np; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,srun; from tpfvet import tmpl
new=ctypes.CDLL('/home/claude/marion/k2/code/k2c_new.so'); 
for f in('ffa_search','ses','events','refine','clean','search'): getattr(new,f).argtypes=getattr(G.L,f).argtypes; getattr(new,f).restype=getattr(G.L,f).restype
G.L=new; rng=np.random.default_rng(11); C1=dict(ban=((0.4,2.0,10.),(2.0,8.0,19.6),(8.0,60.,29.42)),fd=(0.55,0.95)); C3=dict(ban=((0.4,2.0,14.71),(2.0,8.0,19.6),(8.0,60.,29.42)),fd=(0.55,0.95)); T=[0,0]; S=[]
for i in range(40):
    t=np.arange(3700)*G.DT*(1+rng.uniform(-1,1)*1e-5)+3000.+rng.uniform(); w=np.full(3700,1e6,'f4'); w[rng.random(3700)<.05]=0; R=rng.choice([0.15,0.2,0.3]); M=R; P=np.exp(rng.uniform(np.log(.42),np.log(2))); A0=G.LCurve(t,rng.normal(0,1e-3,3700),w,R,M); du=float(G.T14(P,A0.R1)*rng.uniform(.5,1)); T0=3000+rng.uniform(0,P); q=tmpl((t-T0+P/2)%P-P/2,du); r=rng.normal(0,1e-3,3700)-q*7.5/np.sqrt((q**2*w).sum()); A=G.LCurve(t,r,w,R,M,dmax_re=9); s=[A.stats(P,T0-A.tref,du)['S']]
    for k,o in enumerate((C1,C3)):
        c=time.process_time(); g=G.ffa(A,pmax=40.,ngrp=2500,**o); T[k]+=time.process_time()-c; m=np.abs(g[1]/P-1)<.003; s.append(g[0][m].max() if m.any() else 0)
        pk=G.peaks(g[0],g[1],20,smin=4.6); s.append(any(abs(g[1][j]/P-1)<.003 for j in pk))
    S.append(s)
S=np.array(S,float); print('true',S[:,0].mean().round(2),'| 10 min bins: S/N',S[:,1].mean().round(2),'in top 20',S[:,2].mean(),'cpu',round(T[0]/40,4),'| 14.7 min bins: S/N',S[:,3].mean().round(2),'in top 20',S[:,4].mean(),'cpu',round(T[1]/40,4))
