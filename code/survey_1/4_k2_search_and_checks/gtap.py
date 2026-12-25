import requests,io,time,re,pandas as pd
B='https://gea.esac.esa.int/tap-server/tap/async'
def submit(q,upload=None,maxtry=20):
    for k in range(maxtry):
        try:
            data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','PHASE':'RUN','QUERY':q}
            if upload is not None:
                data['UPLOAD']='t1,param:tt'; r=requests.post(B,data=data,files={'tt':('t.xml',upload,'application/x-votable+xml')},timeout=180,allow_redirects=False)
            else: r=requests.post(B,data=data,timeout=120,allow_redirects=False)
            if r.status_code in(303,302): return r.headers['Location']
            print('submit',r.status_code,r.text[:150].replace('\n',' '),flush=True)
        except Exception as e: print('submit',type(e).__name__,flush=True)
        time.sleep(4+3*k)
    return None
def phase(u):
    for k in range(20):
        try:
            r=requests.get(u+'/phase',timeout=60)
            if r.status_code==200: return r.text.strip()
        except Exception as e: pass
        time.sleep(3+k)
    return 'UNKNOWN'
def result(u):
    for k in range(30):
        try:
            r=requests.get(u+'/results/result',timeout=300)
            if r.status_code==200: return r.content
            print('result',r.status_code,flush=True)
        except Exception as e: print('result',type(e).__name__,flush=True)
        time.sleep(3+2*k)
def wait(u,tmax=3600,dt=5):
    t0=time.time()
    while time.time()-t0<tmax:
        p=phase(u)
        if p in('COMPLETED','ERROR','ABORTED'): return p
        time.sleep(dt)
    return 'TIMEOUT'
def error(u):
    try: return requests.get(u+'/error',timeout=60).text[:800]
    except Exception as e: return str(e)[:200]
def run(q,upload=None,tmax=3600):
    u=submit(q,upload)
    if u is None: return None
    p=wait(u,tmax)
    if p!='COMPLETED': print(p,error(u),flush=True); return None
    b=result(u)
    return pd.read_csv(io.BytesIO(b),low_memory=False) if b is not None else None
