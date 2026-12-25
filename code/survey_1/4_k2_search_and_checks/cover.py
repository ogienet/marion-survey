import sys,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import hpx
W='/home/claude/marion/k2/data/'; cov=set()
for f in glob.glob(W+'gh/*.csv'): cov|=set((pd.read_csv(f,usecols=['source_id']).source_id.values>>49).tolist())
p=pd.read_parquet(W+'presel.parquet'); t=pd.read_parquet(W+'k2targets.parquet')[['epic_number','k2_campaign_str']]; p=p.merge(t,on='epic_number'); p=p[p.ra.notna()]; p['px']=hpx.ang2pix_nest(5,p.ra.values,p.dec.values); p['c']=p.px.isin(cov)
r=p.groupby('k2_campaign_str').c.agg(['size','mean']); print(r.T.to_string()); k=pd.read_parquet(W+'presel_kep.parquet'); k=k[k.ra.notna()]; print('kepler covered',np.isin(hpx.ang2pix_nest(5,k.ra.values,k.dec.values),list(cov)).mean(),len(k))
print('pixels covered',len(cov))
