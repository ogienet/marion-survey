import requests,re,os,io,numpy as np,time
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/tess/prf/'; os.makedirs(B,exist_ok=True)
S=requests.Session(); S.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=16))
U='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/'
def one(a):
    st,cam,ccd=a; f=B+'prf_%s_%d_%d.npz'%(st,cam,ccd)
    if os.path.exists(f): return
    for k in range(4):
        try:
            r=S.get(U+'start_%s/cam%d_ccd%d/'%(st,cam,ccd),timeout=60)
            names=sorted(set(re.findall(r'href="(tess[^"]*row\d+-col\d+\.fits)"',r.text)))
            out={}; 
            for n in names:
                q=S.get(U+'start_%s/cam%d_ccd%d/%s'%(st,cam,ccd,n),timeout=60); q.raise_for_status()
                h=fits.open(io.BytesIO(q.content)); m=re.search(r'row(\d+)-col(\d+)',n)
                out['r%d_c%d'%(int(m[1]),int(m[2]))]=np.array(h[0].data,np.float32)
            assert len(out)==25
            np.savez(f,**out); return
        except Exception as e: err=repr(e)[:100]; time.sleep(2)
    print('FAIL',a,err)
t0=time.time()
J=[(st,c,d) for st in ('s0004','s0001') for c in range(1,5) for d in range(1,5)]
with ThreadPoolExecutor(12) as ex: list(ex.map(one,J))
print('done',time.time()-t0,len(os.listdir(B)))
z=np.load(B+'prf_s0004_1_1.npz'); k=list(z.keys())[0]; print(k,z[k].shape,z[k].sum()/81,np.unravel_index(z[k].argmax(),z[k].shape))
