# sector lists (TESScut), target pixel file availability (S3 public bucket), Gaia DR3 neighbours
import requests, pandas as pd, numpy as np, json, os, re, sys, time
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/tess/'
L=pd.concat([pd.read_csv(B+x) for x in ('list.csv','list_extra.csv','list_extra2.csv','list_extra3_used.csv') if os.path.exists(B+x)],ignore_index=True)
U=L.drop_duplicates('tic')
S=requests.Session()
ad=requests.adapters.HTTPAdapter(pool_maxsize=32); S.mount('https://',ad)
def get(url,params=None,tries=5,to=90):
    for k in range(tries):
        try:
            r=S.get(url,params=params,timeout=to)
            if r.status_code==200: return r
            err=r.status_code
        except Exception as e: err=repr(e)[:80]
        time.sleep(1.5*(k+1))
    print('FAIL',url[:100],err); return None
def sect(r):
    q=get('https://mast.stsci.edu/tesscut/api/v0.1/sector',dict(ra=r.ra_2016,dec=r.dec_2016))
    return int(r.tic),[(int(x['sector']),int(x['camera']),int(x['ccd'])) for x in q.json()['results']] if q else None
def tpf(a):
    tic,s=a; t='%016d'%tic
    pre='tess/public/tid/s%04d/%s/%s/%s/%s/'%(s,t[:4],t[4:8],t[8:12],t[12:])
    q=get('https://stpubdata.s3.amazonaws.com/',{'list-type':2,'prefix':pre})
    if q is None: return tic,s,[]
    ks=re.findall(r'<Key>([^<]+_tp\.fits|[^<]+-tp\.fits)</Key>.*?<Size>(\d+)</Size>',q.text)
    return tic,s,[(k,int(z)) for k,z in ks]
def gaia(r):
    f=B+'gaia/%d.csv'%r.tic
    if os.path.exists(f): return
    adql=("SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,phot_variable_flag "
     "FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE(%.6f,%.6f,%.6f))"%(r.ra_2016,r.dec_2016,150/3600.))
    q=get('https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql),to=180)
    if q is not None: open(f,'w').write(q.text)
import sys
old=json.load(open(B+'sectors.json')); oldt=json.load(open(B+'tpfs.json')); U=U[~U.tic.astype(str).isin(old.keys())]; rows=list(U.itertuples())
t0=time.time()
with ThreadPoolExecutor(12) as ex: sec=dict(ex.map(sect,rows))
old.update({str(k):v for k,v in sec.items()}); json.dump(old,open(B+'sectors.json','w'))
print('sectors',time.time()-t0)
jobs=[(k,s[0]) for k,v in sec.items() if v for s in v]
with ThreadPoolExecutor(24) as ex: tp=list(ex.map(tpf,jobs))
D={}
for tic,s,ks in tp:
    if ks: D.setdefault(str(tic),{})[str(s)]=ks
oldt.update(D); json.dump(oldt,open(B+'tpfs.json','w'))
print('tpfs',time.time()-t0,len(jobs))
with ThreadPoolExecutor(8) as ex: list(ex.map(gaia,rows))
print('gaia',time.time()-t0)
for r in rows:
    t=str(r.tic); print(t,len(sec[r.tic] or []),'secs:',','.join(str(s[0])+('*' if str(s[0]) in D.get(t,{}) else '') for s in sec[r.tic]))
