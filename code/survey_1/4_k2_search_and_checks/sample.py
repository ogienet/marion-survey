# build the red dwarf sample: match EPIC/KIC to Gaia DR4 (with proper motion), Mann et al. radii and masses
import glob,numpy as np,pandas as pd; from scipy.spatial import cKDTree
W='/home/claude/marion/k2/data/'
g=pd.concat([pd.read_csv(f,low_memory=False) for f in sorted(glob.glob(W+'gh/*.csv'))]).drop_duplicates('source_id').reset_index(drop=True); print('gaia rows',len(g))
def vec(ra,de): ra,de=np.radians(ra),np.radians(de); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
def at(ep): dt=ep-g.ref_epoch.values; d=np.radians(g.dec.values); return g.ra.values+g.pmra.fillna(0).values*dt/3.6e6/np.cos(d), g.dec.values+g.pmdec.fillna(0).values*dt/3.6e6
trees={ep:cKDTree(vec(*at(ep))) for ep in(2000.0,2015.5)}
def match(d,ide,rad=4.0):
    d=d[d.ra.notna()&d.dec.notna()].reset_index(drop=True); v=vec(d.ra.values,d.dec.values); rows=[]
    for ep,t in trees.items():
        L=t.query_ball_point(v,2*np.sin(np.radians(rad/3600)/2))
        for i,l in enumerate(L):
            for j in l: rows.append((i,j,ep,np.degrees(2*np.arcsin(np.linalg.norm(v[i]-t.data[j])/2))*3600))
    m=pd.DataFrame(rows,columns=['i','j','ep','sep']).sort_values('sep').drop_duplicates(['i','j']); r=pd.concat([d.iloc[m.i.values].reset_index(drop=True).add_prefix('c_'),g.iloc[m.j.values].reset_index(drop=True)],axis=1); r['sep']=m.sep.values; r['ep']=m.ep.values; return r
d=pd.read_parquet(W+'k2targets.parquet').drop_duplicates('epic_number'); p=pd.read_parquet(W+'presel.parquet'); d=d[d.epic_number.isin(p.epic_number)]
r=match(d,'epic'); r=r.rename(columns={'c_epic_number':'epic','c_k2_kepmag':'Kp','c_k2_jmag':'J','c_k2_hmag':'H','c_k2_kmag':'K','c_k2_kmagerr':'eK','c_k2_kepmagflag':'Kpf','c_k2_type':'type','c_k2_spar_prov':'prov','c_k2_propid':'propid'})
k=pd.read_parquet(W+'kepstellar.parquet'); pk=pd.read_parquet(W+'presel_kep.parquet'); k=k[k.kepid.isin(pk.epic_number)]
rk=match(k,'kic'); rk=rk.rename(columns={'c_kepid':'epic','c_kepmag':'Kp','c_jmag':'J','c_hmag':'H','c_kmag':'K','c_kmag_err':'eK'}); rk['Kpf']='kic'; rk['type']='STAR'; rk['nkoi']=rk.c_nkoi; rk['quarters']=rk.c_st_quarters
def props(r):
    r=r.copy(); r['bprp']=r.phot_bp_mean_mag-r.phot_rp_mean_mag; r['G']=r.phot_g_mean_mag; r['MG']=r.G+5*np.log10(r.parallax)-10; r['MK']=r.K+5*np.log10(r.parallax)-10
    # fallback M_K from M_G using stars that have both (running median), also used as a blend check
    a=r[(r.K>0)&(r.eK<0.05)&(r.sep<1)&(r.ruwe<1.4)&(r.parallax/r.parallax_error>20)]; b=np.arange(8.5,18.1,0.25); med=np.array([np.median(a.MK[(a.MG>x-0.25)&(a.MG<x+0.25)]) if ((a.MG>x-0.25)&(a.MG<x+0.25)).sum()>8 else np.nan for x in b]); ok=np.isfinite(med); r['MKg']=np.interp(r.MG,b[ok],med[ok]); r['dMK']=r.MK-r.MKg
    bad=~np.isfinite(r.MK)|(np.abs(r.dMK)>0.9); r['MKsrc']=np.where(bad,'G','2MASS'); r['MKu']=np.where(bad,r.MKg,r.MK); x=r.MKu.clip(4.6,10.8)
    r['R']=1.9515-0.3520*x+0.01680*x**2; z=x-7.5; r['M']=10**(-0.642-0.208*z-8.43e-4*z**2+7.87e-3*z**3+1.42e-4*z**4-2.13e-4*z**5)
    c=r.bprp.clip(1.5,4.8); r['Teff']=3500*(3.245-2.4309*c+1.043*c**2-0.2127*c**3+0.01649*c**4); r.loc[r.bprp.isna()|(r.bprp>4.2),'Teff']=np.nan; r['dist']=1000/r.parallax; return r
r=props(r); rk=props(rk)
for nm,x in(('k2',r),('kep',rk)):
    # best Gaia source per target: close, and brightness consistent with the Kepler magnitude and J
    dm=(x.G-x.Kp); dm=dm-dm.median(); dj=(x.G-x.J); x['score']=x.sep/1.0+np.abs(dm)*np.where(x.Kpf.isin(['gri','kic','BV']),1.5,0.5)
    y=x.sort_values('score').drop_duplicates('epic'); print(nm,'matched',len(y),'sep pct',np.percentile(y.sep,[50,90,99]).round(2),'G-Kp',np.percentile((y.G-y.Kp).dropna(),[1,16,50,84,99]).round(2))
    q=(y.sep<3)&(np.abs(dm.loc[y.index])<np.where(y.Kpf.isin(['gri','kic','BV']),1.6,3.0)); wd=(y.MG>9.5+3.0*(y.bprp-0.0))&(y.bprp<1.7); y=y[q&~wd]
    s=y[(y.MKu>5.9)&(y.MKu<11.2)]; print('  MK>5.9:',len(s),'of',len(y),' R<0.3:',(s.R<0.3).sum(),' R<0.2:',(s.R<0.2).sum(),'no 2MASS K used:',(s.MKsrc=='G').sum()); print('  Kp hist',dict(zip(range(9,21),np.histogram(s.Kp,bins=range(9,22))[0])))
    s.reset_index(drop=True).to_parquet(W+f'sample_{nm}.parquet')
s=pd.read_parquet(W+'sample_k2.parquet'); t=pd.read_parquet(W+'k2targets.parquet')[['epic_number','k2_campaign_str','k2_lcflag']]; t=t[t.epic_number.isin(s.epic)]
print(t.k2_campaign_str.value_counts().to_dict()); mp={'9':[91,92],'10':[102],'11':[111,112]}; rows=[]
for e,c in zip(t.epic_number,t.k2_campaign_str.astype(str)):
    for q in c.replace(' ','').split(','):
        if q=='E': continue
        for z in mp.get(q,[int(q)]): rows.append((e,z))
c=pd.DataFrame(rows,columns=['epic','camp']).drop_duplicates(); c.to_parquet(W+'sample_camp.parquet'); print('star-campaigns',len(c),'stars',c.epic.nunique(),c.camp.value_counts().sort_index().to_dict())
