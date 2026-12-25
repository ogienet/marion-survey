# published signals within 60" of the sample stars, for marking the tables
import sys; sys.path.insert(0,'/home/claude/marion/k2e/code'); import knownk,pandas as pd,numpy as np; from scipy.spatial import cKDTree
W='/home/claude/marion/k2e/data/'; O='/mnt/user-data/outputs/marion/k2e/data/'; k=knownk.table(); m=pd.read_csv('/home/claude/marion/known/master.csv',low_memory=False); m=m[m.ra.notna()&m.dec.notna()&~m.source.astype(str).str.startswith(('K2 planets','Kepler KOI','TOI','Confirmed'))]; k=pd.concat([k,pd.DataFrame(dict(ra=m.ra,dec=m.dec,P=pd.to_numeric(m.period_d,errors='coerce'),name=m.name.astype(str).str.slice(0,24),src=m.source.astype(str).str.slice(0,12)))]); k=k[k.ra.notna()&k.dec.notna()].reset_index(drop=True)
v=lambda a,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]; t=cKDTree(v(k.ra.values,k.dec.values)); R=[]
for f in('sample_k2','sample_kep'):
    s=pd.read_parquet(W+f+'.parquet').drop_duplicates('epic'); L=t.query_ball_point(v(s.c_ra.values,s.c_dec.values),np.radians(60/3600.))
    for e,l in zip(s.epic,L): R+=[(int(e),k.P[j],str(k['name'][j])) for j in l]
x=pd.read_csv(W+'extra_known.csv'); R+=[(int(e),p,str(s)[:26]) for e,p,s in zip(x.epic,x.period,x.src)]; r=pd.DataFrame(R,columns=['epic','period','name']); r['pr']=r.period.round(3); r=r.drop_duplicates(['epic','pr']).drop(columns='pr'); r.to_csv(O+'known_by_star.csv',index=False); print(len(r),'rows on',r.epic.nunique(),'stars')
