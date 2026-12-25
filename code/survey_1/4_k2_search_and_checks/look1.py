import pandas as pd,numpy as np
d=pd.read_parquet('data/k2targets.parquet')
print(d.drop_duplicates('epic_number').shape)
dup=d[d.epic_number.duplicated(keep=False)].sort_values('epic_number'); print(dup.head(6).T.to_string()[:4000])
u=d.sort_values('k2_teff').drop_duplicates('epic_number').copy()
u['KJ']=u.k2_kepmag-u.k2_jmag
print('no J',u.k2_jmag.isna().sum(),'no Kp',u.k2_kepmag.isna().sum(), 'type',u.k2_type.value_counts().to_dict())
print(np.histogram(u.KJ.dropna(),bins=np.arange(-1,8,0.5)))
print('teff<4000',(u.k2_teff<4000).sum(),'rad<0.45',(u.k2_rad<0.45).sum(),'rad<0.6',(u.k2_rad<0.6).sum())
print(u.k2_kepmag.describe())
m=(u.KJ>2.0)&(u.k2_rad<0.6); print(m.sum()); print(np.histogram(u.k2_kepmag[m],bins=np.arange(8,22,1)))
print(u.k2_kepmagflag.value_counts().head(20))
