# injected transits: does the coarse (fast) folding search find what the fine one finds?
import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,pandas as pd,srun,numpy as np
from tpfvet import tmpl
W='/home/claude/marion/k2/data/'; st=srun.Store([5]); s=pd.read_parquet(W+'sample_k2.parquet').set_index('epic'); rng=np.random.default_rng(5); ids=[int(x) for x in rng.permutation(s.index[s.index.isin(list(st.d[5]['ix']))])[:160]]
FINE=dict(ban=((0.4,2.0,10.),(2.0,8.0,14.7),(8.0,60.,19.6)),fd=(0.5,0.75,1.05)); C1=dict(ban=((0.4,2.0,10.),(2.0,8.0,19.6),(8.0,60.,29.42)),fd=(0.55,0.95)); C2=dict(ban=((0.4,2.0,12.),(2.0,8.0,19.6),(8.0,60.,24.5)),fd=(0.55,0.95))
R={k:[] for k in('fine','c1','c2')}; T={k:0. for k in R}
for e in ids:
    x=st.get(e,5,'E')
    if x is None: continue
    t,r,w=x; Rs,M=float(s.R[e]),float(s.M[e]); A0=G.LCurve(t,r,w,Rs,M); P=float(np.exp(rng.uniform(np.log(0.5),np.log(26)))); b=rng.uniform(0,.85); du=float(G.T14(P,A0.R1)*np.sqrt(1-b*b)); T0=float(np.nanmin(t)+rng.uniform(0,P)); ph=(t-T0+P/2)%P-P/2; q=np.nan_to_num(tmpl(ph,du)); g=(w>0)&(q>0); Q=(q[g]**2*w[g]).sum(); 
    if Q<=0: continue
    dep=7.8*A0.rn(du)/np.sqrt(Q); r2=(r-dep*q).astype('f4'); A=G.LCurve(t,r2,w,Rs,M,dmax_re=6)
    y=A.stats(P,T0-A.tref,du); 
    if y is None or y['ntr']<3: continue
    for k,o in(('fine',FINE),('c1',C1),('c2',C2)):
        c0=time.process_time(); g_=G.ffa(A,pmax=min(42.,A.Tb/1.9),ngrp=2500,**o); T[k]+=time.process_time()-c0; best=(0,0,0); hit=0
        for i in G.peaks(g_[0],g_[1],20,smin=4.6):
            z=A.refine(g_[1][i],g_[2][i],float(g_[3][i])); u=A.stats(z[1],z[2],z[3])
            if u is None or u['ntr']<3: continue
            sc=srun.score(u)
            if abs(z[1]/P-1)<0.004 and abs((z[2]+A.tref-T0+P/2)%P-P/2)<0.6*du+.01: hit=max(hit,u['S'])
            if sc>best[0]: best=(sc,z[1],u['S'])
        R[k].append((y['S'],hit,abs(best[1]/P-1)<0.004))
for k in R: a=np.array(R[k]); print(k,len(a),'true S med',np.median(a[:,0]).round(2),'found in peaks',(a[:,1]>0).mean().round(3),'median recovered S',np.median(a[a[:,1]>0,1]).round(2),'is the best',a[:,2].mean().round(3),'cpu per search',round(T[k]/len(a),3))
