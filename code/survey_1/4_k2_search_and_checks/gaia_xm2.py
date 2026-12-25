import sys,os; sys.path.insert(0,'/home/claude/marion/k2/code'); import gtap,time,io,pandas as pd,numpy as np,concurrent.futures as cf
from astropy.table import Table
O='/home/claude/marion/k2/data/gx/'; os.makedirs(O,exist_ok=True)
d=pd.read_parquet('/home/claude/marion/k2/data/presel.parquet').sort_values('epic_number').reset_index(drop=True)
k=pd.read_parquet('/home/claude/marion/k2/data/presel_kep.parquet').sort_values('epic_number').reset_index(drop=True)
Q="""SELECT u.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe, g.ipd_frac_multi_peak, g.phot_variable_flag, g.teff, g.fraction_double_lined, g.ref_epoch
FROM tap_upload.t1 AS u JOIN gaiadr4.gaia_source AS g ON DISTANCE(POINT('ICRS',u.ra,u.dec),POINT('ICRS',g.ra,g.dec))<0.0034
WHERE g.parallax>1.2 AND g.parallax/g.parallax_error>4 AND g.phot_g_mean_mag+5*LOG10(g.parallax)-10>8.5"""
N=3000; jobs=[('kep',i,k.iloc[i:i+N]) for i in range(0,len(k),N)]+[('k2',i,d.iloc[i:i+N]) for i in range(0,len(d),N)]
def do(j):
    nm,i,s=j; f=f'{O}{nm}_{i:06d}.csv'
    if os.path.exists(f): return
    t=Table.from_pandas(s,index=False); b=io.BytesIO(); t.write(b,format='votable'); t0=time.time()
    for a in range(3):
        r=gtap.run(Q,b.getvalue(),tmax=1500)
        if r is not None: r.to_csv(f+'.t',index=False); os.replace(f+'.t',f); print(nm,i,len(s),r.shape,round(time.time()-t0),flush=True); return
    print(nm,i,'FAILED',round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(4) as ex: list(ex.map(do,jobs))
print('DONE',flush=True)
