import sys,time,cProfile,pstats; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,pandas as pd,srun,numpy as np
W='/home/claude/marion/k2/data/'; st=srun.Store([5]); s=pd.read_parquet(W+'sample_k2.parquet').set_index('epic'); ids=[int(x) for x in s.index[s.index.isin(list(st.d[5]['ix']))][30:60]]
def go():
    for x in ids: srun.star(st,x,[5],float(s.R[x]),float(s.M[x]))
c0=time.process_time(); p=cProfile.Profile(time.process_time); p.runcall(go); print('cpu',time.process_time()-c0); pstats.Stats(p).sort_stats('tottime').print_stats(9)
