import sys,json; sys.path.insert(0,'/home/claude/marion/sib'); from duofit import fit
import numpy as np,pandas as pd
x=pd.read_parquet('/home/claude/marion/k2d/data/sample_k2.parquet').drop_duplicates('epic').set_index('epic').loc[211970147]
R_={'211904757':(211904757,[(5,2318.31),(16,3301.97),(18,3453.29)],.3411,.3239,3554.,dict(eR=.03,P=75.6658,cyc=[-13,0,2],T14=3.7)),'211407372':(211407372,[(5,2322.63),(5,2365.21),(18,3429.71)],.4590,.4560,3706.,dict(eR=.03,P=42.58,cyc=[-1,0,25],T14=2.7)),
'211711685':(211711685,[(5,2323.75),(5,2373.60),(16,3270.77),(16,3320.61),(18,3420.30)],.9162,.9417,5491.9,dict(eR=.04,P=49.8432,cyc=[-19,-18,0,1,3],T14=6.1,paths=('sib/vp_all/',))),'211514919':(211514919,[(16,3288.10),(16,3338.43),(18,3439.10)],1.0865,1.0499,5906.4,dict(eR=.04,P=50.3326,cyc=[0,1,3],T14=6.2)),
'212157852':(212157852,[(5,2319.70),(16,3330.93),(18,3422.86)],.9422,.9638,5584.4,dict(eR=.04,P=91.9306,cyc=[-11,0,1],T14=7.,src='bright')),'211970147':(211970147,[(5,2346.91),(16,3308.545),(18,3445.92)],float(x.R),float(x.M),float(x.Teff),dict(eR=.04,P=68.688,cyc=[-14,0,2],T14=2.1)),'211828663':(211828663,[(5,2351.287),(16,3305.334),(18,3435.43)],.5865,.5767,3695.,dict(eR=.03,P=43.366,cyc=[-22,0,3],T14=2.5))}
out={}
for k in sys.argv[1:] or R_:
    e,d,R,M,T,kw=R_[k]; o,S=fit(e,d,R,M,T,free=True,verbose=False,**kw); n=np.array(kw['cyc']); t=np.array(o['tc'])[:,0]; s=np.array(o['tc'])[:,1]; w=1/s**2; A=np.c_[np.ones(len(n)),n]; C=np.linalg.inv((A*w[:,None]).T@A); p=C@((A*w[:,None]).T@t); r=t-A@p
    print(k,'times',[(round(a,4),round(b,4)) for a,b in zip(t,s)],'P %.5f+-%.5f T0 %.4f'%(p[1],C[1,1]**.5,p[0]),'O-C min',(r*1440).round(1),'sigma',(r/s).round(1),'chi2 %.2f dof %d'%((r**2*w).sum(),len(n)-2),'k',np.round(o['k'],5),'T14',np.round(o['T14_h'],2),flush=True); out[k]=dict(t=t.tolist(),s=s.tolist(),P=p[1],eP=C[1,1]**.5,oc=(r*1440).tolist(),chi2=float((r**2*w).sum()))
json.dump(out,open('/home/claude/marion/sib/free4.json','w'),indent=0)
