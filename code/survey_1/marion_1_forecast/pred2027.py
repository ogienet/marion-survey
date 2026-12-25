
import sys,os; sys.path.insert(0,'/home/claude/skeptic/ttv'); os.chdir('/home/claude/skeptic/ttv')
from direct import *
import pickle, numpy as np, pandas as pd, datetime as dt
res=pickle.load(open(OUT+'res_1_B_opt_v2.pkl','rb')); D=Data(res); M=Direct(D)
z=np.load(OUT+'direct_s1_Bv2_se02.npz'); k=len(z['X'])//2; Y=z['X'][k:].reshape(-1,10); C=z['C'][k:].ravel(); rng=np.random.default_rng(3); i=rng.choice(len(Y),600,replace=False); Y=Y[i]; C=C[i]
D.tmax=4772.; rows=[]
for s,y in enumerate(Y):
    a,b=M.times(y); heavy=np.exp(y[1])>6.9
    for p,t in (('b',a),('c',b)):
        P,T0=D.pl[p][:2]; n=np.round((t-T0)/P); oc=(t-T0-n*P)*1440; g=t>4400; rows+=[(s,heavy,p,int(q),float(w),float(o)) for q,w,o in zip(n[g],t[g],oc[g])]
R=pd.DataFrame(rows,columns='s heavy p n t oc'.split()); R['month']=[(dt.datetime(2014,12,8,12)+dt.timedelta(days=x)).strftime('%Y-%m') for x in R.t]; R.to_pickle('/home/claude/marion/m1/pred2027.pkl')
print('solutions: heavy share %.2f'%(np.exp(Y[:,1])>6.9).mean(), 'pl',{p:D.pl[p][:2] for p in 'bc'})
for p in 'bc':
    for name,g in (('all',R[R.p==p]),('lighter',R[(R.p==p)&~R.heavy]),('heavier',R[(R.p==p)&R.heavy])):
        q=g.groupby('month').oc.quantile([.025,.16,.5,.84,.975]).unstack(); print(p,name); print(q.round(1).to_string())
