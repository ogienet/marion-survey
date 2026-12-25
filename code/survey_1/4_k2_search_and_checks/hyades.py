import sys,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import qp,vetpix as V; EXP=qp.EXP
S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic'); e=210754620; P,T0,du=5.25748,2232.1097,0.045; R={}
T=qp.tess(17382436,(43,44,70,71),P,T0,.07,None)
for d in(.03,.045,.06): qp.total(T,P,T0,d,[q.dt_ for q in T],label='TESS')
for c in(4,13): R[c]=qp.k2(e,c,S.loc[e],[(P,T0,du)],0.6334)
for nm in('all','small'):
    for d in(.03,.045,.06): qp.total([R[4][nm],R[13][nm]],P,T0,d,[EXP,EXP],label=f'K2 {nm}')
for q in (R[4]['all'],R[4]['small'],R[13]['all'],R[13]['small'],*T): q.Ki=None
pickle.dump(dict(k2=R,tess=T),open(V.W+'out/top/210754620_qp.pkl','wb')); print('HYDONE')
