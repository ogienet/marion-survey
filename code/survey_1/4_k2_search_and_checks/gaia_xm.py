import sys,os; sys.path.insert(0,'/home/claude/marion/k2/code'); import gtap,time,io,pandas as pd,numpy as np
from astropy.table import Table
os.makedirs('/home/claude/marion/k2/data/gx',exist_ok=True)
d=pd.read_parquet('/home/claude/marion/k2/data/k2targets.parquet').drop_duplicates('epic_number'); d=d[['epic_number','ra','dec']].sort_values('epic_number').reset_index(drop=True)
k=pd.read_parquet('/home/claude/marion/k2/data/kepstellar.parquet').rename(columns={'kepid':'epic_number'})[['epic_number','ra','dec']]
Q="""SELECT u.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe, g.ipd_frac_multi_peak, g.phot_variable_flag, g.teff, g.fraction_double_lined, g.ref_epoch
FROM tap_upload.t1 AS u JOIN gaiadr4.gaia_source AS g ON DISTANCE(POINT('ICRS',u.ra,u.dec),POINT('ICRS',g.ra,g.dec))<0.0034
WHERE g.parallax>1.3 AND g.parallax_over_error>4 AND g.phot_g_mean_mag+5*LOG10(g.parallax)-10>8.7"""
N=25000; jobs=[('k2',i,d.iloc[i:i+N]) for i in range(0,len(d),N)]+[('kep',i,k.iloc[i:i+N]) for i in range(0,len(k),N)]
for nm,i,s in jobs:
    f=f'/home/claude/marion/k2/data/gx/{nm}_{i:06d}.csv'
    if os.path.exists(f): continue
    t=Table.from_pandas(s,index=False); b=io.BytesIO(); t.write(b,format='votable'); t0=time.time(); r=gtap.run(Q,b.getvalue(),tmax=2400)
    if r is None: print(nm,i,'FAILED',round(time.time()-t0),flush=True); continue
    r.to_csv(f,index=False); print(nm,i,len(s),r.shape,round(time.time()-t0),flush=True)
