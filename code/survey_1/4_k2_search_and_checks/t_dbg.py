import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import srun,k2pipe as G,pandas as pd,numpy as np
s=pd.read_parquet(srun.W+'sample_k2.parquet').set_index('epic'); st=srun.Store([1,3])
for e,c in ((201912552,1),(205913009,3)):
    i,r=srun.star(st,e,[c],float(s.R[e]),float(s.M[e])); print({k:v for k,v in i.items() if k!='dips'})
    t,rr,w=st.get(e,c,'E'); A=G.LCurve(t,rr,w,float(s.R[e]),float(s.M[e])); g=G.ffa(A,pmax=min(42.,A.Tb/1.9),ngrp=2500,**srun.FAST)
    for j in G.peaks(g[0],g[1],6,smin=4.6): b=A.refine(g[1][j],g[2][j],float(g[3][j])); x=A.stats(b[1],b[2],b[3]); print(round(float(g[0][j]),1),round(g[1][j],3),'->',{k:round(float(v),2) for k,v in x.items() if k in('S','ntr','chi','S1')})
