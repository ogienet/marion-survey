import sys,time,ctypes,numpy as np; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,pandas as pd
new=G.L

import srun; W='/home/claude/marion/k2/data/'; st=srun.Store([5]); s=pd.read_parquet(W+'sample_k2.parquet').set_index('epic'); e=211924657; t,r,w=st.get(e,5,'E'); A=G.LCurve(t,r,w,float(s.R[e]),float(s.M[e])); 
t0=time.time(); g=G.ffa(A,pmax=40.,ngrp=2500); print('ffa',round(time.time()-t0,3),'s, best',g[1][g[0].argmax()],g[0].max())
t0=time.time(); 
for x in(s.index[s.index.isin(list(st.d[5]['ix']))][:30]): srun.star(st,int(x),[5],float(s.R[x]),float(s.M[x]))
print('30 stars',round(time.time()-t0,2),'s wall',round(time.process_time(),2),'s cpu in total')
