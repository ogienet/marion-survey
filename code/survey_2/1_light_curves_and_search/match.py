
import pandas as pd,numpy as np,requests,io,time,concurrent.futures as cf,os
from astropy.table import Table
O='/home/claude/marion/k2e/data/'; s=pd.read_parquet(O+'tomatch.parquet'); print('to match',len(s),flush=True)
def job(i):
    f=O+f'gx/{i:06d}.csv'
    if os.path.exists(f): return
    t=Table.from_pandas(s.iloc[i:i+700],index=False); q_="SELECT t.epic_number, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe FROM TAP_UPLOAD.my_table t, gaia_dr3_source g WHERE CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',t.ra,t.dec,0.0012))=1 AND g.parallax>0.9 AND g.parallax>4*g.parallax_error"
    for k in range(4):
        try:
            v=io.BytesIO(); t.write(v,format='votable'); q=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(QUERY=q_,FORMAT='csv',UPLOAD='my_table,param:table'),files={'table':('t.xml',v.getvalue(),'application/x-votable+xml')},timeout=600)
            if q.status_code==200 and q.text.startswith('epic_number'): open(f,'w').write(q.text); return
        except Exception as e: pass
        time.sleep(4+4*k)
    print(i,'failed',flush=True)
t0=time.time()
with cf.ThreadPoolExecutor(5) as ex:
    for n,_ in enumerate(ex.map(job,range(0,len(s),700))):
        if n%15==0: print(n*700,round(time.time()-t0),'s',flush=True)
print('DONE',round(time.time()-t0),flush=True)
