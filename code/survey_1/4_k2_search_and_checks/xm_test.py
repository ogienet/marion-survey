import requests,io,pandas as pd,time
d=pd.read_parquet('data/k2targets.parquet').drop_duplicates('epic_number')
s=d.sample(2000,random_state=1)[['epic_number','ra','dec']]
for base in ['http://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync','https://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync','https://cdsxmatch.cds.unistra.fr/xmatch/api/v1/sync']:
    t0=time.time()
    try:
        r=requests.post(base,data={'request':'xmatch','distMaxArcsec':8,'RESPONSEFORMAT':'csv','cat2':'vizier:I/355/gaiadr3','colRA1':'ra','colDec1':'dec'},files={'cat1':('t.csv',s.to_csv(index=False))},timeout=300)
        print(base,r.status_code,len(r.text),round(time.time()-t0,1)); print(r.text[:1500]); 
        if r.status_code==200: break
    except Exception as e: print(base,type(e).__name__,str(e)[:200])
