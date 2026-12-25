import requests,io,pandas as pd,sys
T='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def q(s,timeout=300):
    r=requests.get(T,params={'query':s,'format':'csv'},timeout=timeout); 
    if r.status_code!=200: print(r.status_code,r.text[:500]); return None
    return pd.read_csv(io.StringIO(r.text),low_memory=False)
for t in ['K2TARGETS','KEPLERSTELLAR']:
    c=q(f"select column_name,datatype from TAP_SCHEMA.columns where table_name='{t}'"); print(t,len(c)); print(' '.join(c.column_name.astype(str)))
d=q("select * from k2targets where rownum<4"); print(d.T.to_string())
d=q("select * from keplerstellar where rownum<3"); print(d.T.to_string()[:9000])
