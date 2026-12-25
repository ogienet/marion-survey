
import glob,numpy as np,pandas as pd,sys
W='/home/claude/marion/k2e/data/'; hosts=set(int(x) for x in open(W+'hosts.txt').read().split())
g=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(W+'gx/*.csv'))],ignore_index=True); al=pd.read_parquet(W+'k2targets.parquet').drop_duplicates('epic_number'); m=g.merge(al,on='epic_number',suffixes=('','_k')); print('pairs',len(m),'stars',m.epic_number.nunique())
dt=16.; m['ra0']=m.ra-m.pmra*dt/3.6e6/np.cos(np.radians(m.dec)); m['dec0']=m.dec-m.pmdec*dt/3.6e6; m['sep']=np.hypot((m.ra0-m.ra_k)*np.cos(np.radians(m.dec)),m.dec0-m.dec_k)*3600; m['dm']=m.phot_g_mean_mag-m.k2_kepmag; m['score']=m.sep+1.5*np.abs(m.dm-np.nanmedian(m.dm)); m=m.sort_values('score').drop_duplicates('epic_number'); m=m[(m.sep<3.5)&(np.abs(m.dm)<1.2)]
m['MK']=m.k2_kmag+5*np.log10(m.parallax)-10; m['MG']=m.phot_g_mean_mag+5*np.log10(m.parallax)-10; m['bprp']=m.phot_bp_mean_mag-m.phot_rp_mean_mag
j=pd.read_csv('/home/claude/marion/fpp/tr110/src/triceratops/data/mamajek_dwarf_sequence.csv',comment='#'); j=j[j.M_Ks.notna()&j.Msun.notna()].sort_values('M_Ks'); j=j[(j.M_Ks>1.9)&(j.M_Ks<9.5)]; f=lambda c,x:np.interp(x,j.M_Ks,j[c])
for c,o in (('R_Rsun','R'),('Msun','M'),('Teff','Teff')): m[o]=f(c,m.MK)
# evolved stars or bad matches: the color must agree with a dwarf of that brightness
jb=j[j.BpRp.notna()]; m['cdw']=np.interp(m.MK,jb.M_Ks,jb.BpRp); m['dcol']=m.bprp-m.cdw; h=m.epic_number.isin(hosts)
ok=m.MK.between(2.9,5.0)&(m.k2_kepmag<13.2)&(m.dcol.between(-.25,.22)); okh=h&m.MK.between(1.5,9.4); print('dwarfs',int(ok.sum()),'hosts',int(okh.sum()),'hosts among dwarfs',int((ok&h).sum())); s=m[ok|okh].copy()
print(s[['R','M','Teff','k2_kepmag','dcol']].describe().round(2).to_string())
q=pd.DataFrame(dict(epic=s.epic_number,c_ra=s.ra_k,c_dec=s.dec_k,ra=s.ra,dec=s.dec,pmra=s.pmra,pmdec=s.pmdec,parallax=s.parallax,ruwe=s.ruwe,G=s.phot_g_mean_mag,bprp=s.bprp,Kp=s.k2_kepmag,J=s.k2_jmag,H=s.k2_hmag,K=s.k2_kmag,MKu=s.MK,R=s.R,M=s.M,Teff=s.Teff,dist=1000/s.parallax,source_id=s.source_id,ref_epoch=2016.0,camps0=s.k2_campaign_str,host=s.epic_number.isin(hosts))).reset_index(drop=True); q.to_parquet(W+'sample_k2.parquet')
mp={'9':[91,92],'10':[102],'11':[111,112]}; rows=[]; al=pd.read_parquet(W+'k2targets.parquet')[['epic_number','k2_campaign_str']]; al=al[al.epic_number.isin(q.epic)]
for e,c in zip(al.epic_number,al.k2_campaign_str.astype(str)):
    for x in c.replace(' ','').split(','):
        if x=='E' or not x.isdigit(): continue
        for z in mp.get(x,[int(x)]): rows.append((int(e),z))
sc=pd.DataFrame(rows,columns=['epic','camp']).drop_duplicates(); sc.to_parquet(W+'sample_camp.parquet'); print(len(sc),'star-campaigns',sc.camp.value_counts().sort_index().to_dict())
