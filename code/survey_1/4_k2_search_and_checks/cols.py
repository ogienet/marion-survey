import requests,io,pandas as pd,sys
T='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def q(s,timeout=300):
    r=requests.get(T,params={'query':s,'format':'csv'},timeout=timeout); 
    if r.status_code!=200: print(r.status_code,r.text[:500]); return None
    return pd.read_csv(io.StringIO(r.text))
pd.set_option('display.width',250); pd.set_option('display.max_columns',300); pd.set_option('display.max_colwidth',80)
d=q("select * from TAP_SCHEMA.tables"); print(d[['table_name','description']].to_string())
for t in ['k2targets','keplerstellar','k2pandc','cumulative','ps','toi','pscomppars']:
    c=q(f"select column_name,datatype from TAP_SCHEMA.columns where table_name='{t}'"); print(t,len(c)); print(' '.join(c.column_name))
g=pd.read_pickle('/home/claude/marion/gaia_md.pkl'); print(type(g)); 
try: print(g.head(), g.shape, g.dtypes)
except Exception as e: print(e, str(g)[:500])
