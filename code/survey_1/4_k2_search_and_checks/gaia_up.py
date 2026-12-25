import requests,io,pandas as pd,time,re
from astropy.table import Table
d=pd.read_parquet('data/k2targets.parquet').drop_duplicates('epic_number')
s=d.sample(500,random_state=1)[['epic_number','ra','dec']]
t=Table.from_pandas(s,index=False); b=io.BytesIO(); t.write(b,format='votable'); b=b.getvalue()
Q="""SELECT u.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe
FROM tap_upload.t1 AS u JOIN gaiadr4.gaia_source AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ra,u.dec,0.0022))"""
for base in ['https://gea.esac.esa.int/tap-server/tap/sync','https://gaia.ari.uni-heidelberg.de/tap/sync']:
    q=Q if 'esac' in base else Q.replace('gaiadr4.gaia_source','gaiadr3.gaia_source')
    t0=time.time()
    for k in range(3):
        try:
            r=requests.post(base,data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q,'UPLOAD':'t1,param:tt'},files={'tt':('t.xml',b,'application/x-votable+xml')},timeout=300)
            print(base,r.status_code,len(r.text),round(time.time()-t0,1)); print(r.text[:900]); 
            if r.status_code==200: break
        except Exception as e: print(base,type(e).__name__,str(e)[:200])
        time.sleep(5)
r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':"SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4%'"},timeout=100); print(r.status_code,r.text[:6000])
