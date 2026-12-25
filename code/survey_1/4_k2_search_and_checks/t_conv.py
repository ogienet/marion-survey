import sys,time,ctypes,numpy as np; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,srun
new=ctypes.CDLL('/home/claude/marion/k2/code/k2c_new.so'); new.ffa_search.argtypes=G.L.ffa_search.argtypes; old=G.L
rng=np.random.default_rng(3); t=np.arange(3700)*G.DT+3000.; r=rng.normal(0,1e-3,3700).astype('f4'); w=np.full(3700,1e6,'f4'); w[rng.random(3700)<.05]=0; ph=(t-3001.3+1.55)%3.1-1.55; r[np.abs(ph)<.03]-=1.5e-3
A=G.LCurve(t,r,w,0.3,0.28); R={}
for nm,l in(('old',old),('new',new),('old2',old),('new2',new)):
    G.L=l; c=time.process_time(); 
    for i in range(10): g=G.ffa(A,pmax=40.,ngrp=2500,**srun.FAST)
    R[nm]=g; print(nm,round((time.process_time()-c)/10,4),'s cpu')
print('max difference in S/N',np.abs(R['old'][0]-R['new'][0]).max(),'same periods',np.mean(np.isclose(R['old'][1],R['new'][1])).round(4),'best',R['new'][1][R['new'][0].argmax()])
