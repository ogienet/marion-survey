import pandas as pd,numpy as np
d=pd.read_parquet('/home/claude/marion/k2/data/k2targets.parquet').drop_duplicates('epic_number').copy()
d['KJ']=d.k2_kepmag-d.k2_jmag; d['JK']=d.k2_jmag-d.k2_kmag; d['JH']=d.k2_jmag-d.k2_hmag; d['HK']=d.k2_hmag-d.k2_kmag; d['rJ']=d.k2_rmag-d.k2_jmag; d['W']=d.k2_w1mag-d.k2_w2mag; fl=d.k2_kepmagflag.fillna('none')
print(fl.value_counts().to_dict())
for f in ['gri','JHK','J','BV','none']:
    s=d[fl==f]; print(f,len(s),'KJ>2.1',(s.KJ>2.1).sum(),'KJ>1.9',(s.KJ>1.9).sum(),'JK>.7',(s.JK>.7).sum(),'noJ',s.k2_jmag.isna().sum(),'type',s.k2_type.value_counts().to_dict(),'Kp',s.k2_kepmag.quantile([.05,.5,.95]).tolist(), 'teff<4100',(s.k2_teff<4100).sum())
pm=np.hypot(d.k2_pmra,d.k2_pmdec); print('pm known',pm.notna().sum(),'pm>50',(pm>50).sum())
# giants flagged in Huber+16 as logg<3.5 are dropped later with Gaia
sel=((fl=='gri')&((d.KJ>2.05)|(d.rJ>2.0)))|((fl=='BV')&(d.KJ>1.85))|(fl.isin(['JHK','J','none'])&((d.JK>0.68)|d.JK.isna()))|((d.k2_teff<4000)&(d.k2_logg>4))|((pm>80)&((d.KJ>1.7)|d.KJ.isna()))|(d.k2_jmag.isna()&(d.k2_type!='EXTENDED'))
sel&=~((d.k2_logg<3.3)&(pm.fillna(0)<30))
s=d[sel]; print('selected',len(s), s.k2_type.value_counts().to_dict(), 'noJ',s.k2_jmag.isna().sum()); s[['epic_number','ra','dec']].to_parquet('/home/claude/marion/k2/data/presel.parquet')
k=pd.read_parquet('/home/claude/marion/k2/data/kepstellar.parquet'); k['KJ']=k.kepmag-k.jmag; ks=k[((k.KJ>1.95)|(k.teff<4000)|k.jmag.isna()|k.teff.isna())&~((k.logg<3.3)&(k.kepmag<14.5))]; print('kepler',len(k),'sel',len(ks),'KJ>1.95',(k.KJ>1.95).sum(),'teff<4000',(k.teff<4000).sum()); ks[['kepid','ra','dec']].rename(columns={'kepid':'epic_number'}).to_parquet('/home/claude/marion/k2/data/presel_kep.parquet')
