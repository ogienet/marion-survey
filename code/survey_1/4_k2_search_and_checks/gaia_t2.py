import sys; sys.path.insert(0,'code'); import gtap,time,io,pandas as pd
from astropy.table import Table
d=pd.read_parquet('data/k2targets.parquet').drop_duplicates('epic_number'); d['KJ']=d.k2_kepmag-d.k2_jmag; d=d[d.KJ>2]
s=d.sample(3000,random_state=1)[['epic_number','ra','dec']]
t=Table.from_pandas(s,index=False); b=io.BytesIO(); t.write(b,format='votable'); b=b.getvalue()
Q="""SELECT u.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe
FROM tap_upload.t1 AS u JOIN gaiadr4.gaia_source AS g ON DISTANCE(POINT('ICRS',u.ra,u.dec),POINT('ICRS',g.ra,g.dec))<0.0022"""
t0=time.time(); r=gtap.run(Q,b,tmax=400); print(None if r is None else r.shape,time.time()-t0,flush=True)
if r is not None: print(r.head())
