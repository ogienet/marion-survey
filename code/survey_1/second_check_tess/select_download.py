# choose up to 6 sectors per star (spread over the years, short exposures, with predicted dips), download pixels
import requests, json, io, zipfile, numpy as np, pandas as pd, os, sys, time, threading, warnings
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
warnings.filterwarnings('ignore')
B='/home/claude/skeptic/tess/'
L=pd.concat([pd.read_csv(B+x) for x in ('list.csv','list_extra.csv','list_extra2.csv','list_extra3_used.csv') if os.path.exists(B+x)],ignore_index=True); SEC=json.load(open(B+'sectors.json')); TP=json.load(open(B+'tpfs.json')); ST={int(k):v for k,v in json.load(open(B+'sectimes.json')).items() if v}
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 6
FAINT={232563862:14,141866237:14,198207255:14,308267017:14,257063375:14,278986868:14,118391363:14,319259160:14,421939803:14,290408720:14,265349929:14,139348048:14,66669662:14,52280726:14,382526856:14,32092042:24,300202711:14,17382436:14,349274775:12,287080032:12,313307040:12}
def ntr(P,t0,a,b):
    n1=np.ceil((a+0.6-t0)/P); n2=np.floor((b-1.0-t0)/P); return max(0,int(n2-n1+1))
def choose(tic,nmax):
    g=L[L.tic==tic]; secs=[s[0] for s in SEC[str(tic)] if s[0] in ST]
    W={}
    for s in secs:
        a,b=ST[s]; w=0
        for r in g.itertuples():
            n=ntr(r.period_d,r.t0_btjd,a,b); f=1.0
            if s<27: f=1.0 if str(s) in TP.get(str(tic),{}) else (0.75 if r.dur_h>=1.2 else 0.6)
            elif s<56: f=1.0 if str(s) in TP.get(str(tic),{}) else 0.9
            w+=n/ max(1e-9,27./r.period_d) *f
        W[s]=w
    pick=[]
    for r in g.itertuples():        # the sector that holds the claimed time zero
        for s in secs:
            if ST[s][0]<=r.t0_btjd<ST[s][1] and s not in pick and W[s]>0: pick.append(s)
    pick=pick[:3]
    while len(pick)<nmax:
        best=None
        for s in secs:
            if s in pick or W[s]<=0: continue
            c=(s-1)//13; k=sum((p-1)//13==c for p in pick); v=W[s]*0.6**k
            if best is None or v>best[0]: best=(v,s)
        if best is None: break
        pick.append(best[1])
    return sorted(pick)
loc=threading.local()
def ses():
    if not hasattr(loc,'s'): loc.s=requests.Session()
    return loc.s
def binned(t,x,n):
    m=len(t)//n; return x[:m*n].reshape((m,n)+x.shape[1:])
def fetch(a):
    tic,s,ra,dec=a; f=B+'cut/%d_s%04d.npz'%(tic,s)
    if os.path.exists(f): return f,'have'
    kind='tpf' if (s<56 and str(s) in TP.get(str(tic),{})) else 'ffi'
    for k in range(4):
        try:
            if kind=='tpf':
                key=[x[0] for x in TP[str(tic)][str(s)] if x[0].endswith('_tp.fits') and 'fast' not in x[0]]
                if not key: kind='ffi'; continue
                r=ses().get('https://stpubdata.s3.amazonaws.com/'+key[0],timeout=300)
                if r.status_code!=200: raise IOError(r.status_code)
                h=fits.open(io.BytesIO(r.content)); d=h[1].data
                t=np.array(d['TIME'],float); q=np.array(d['QUALITY'],np.int32); fl=np.array(d['FLUX'],np.float32)+np.array(d['FLUX_BKG'],np.float32)
                bad=(q&(1|2|4|8|16|32|128|512|1024*0|4096))!=0
                fl[bad]=np.nan
                # bin 3 x 120 s = 360 s on the cadence grid
                T=binned(t,t,3); F=binned(t,fl,3); Q=binned(t,q,3)
                with np.errstate(all='ignore'):
                    t2=np.nanmean(np.where(np.isfinite(T),T,np.nan),1); f2=np.nanmean(F,1).astype(np.float32); n2=np.isfinite(F[:,:,F.shape[2]//2,F.shape[3]//2]).sum(1)
                q2=np.bitwise_or.reduce(Q,axis=1); q2=np.where(n2>=2,q2&2048,q2|128)
                w=h[2].header.tostring(); exp=360.; cam,ccd=h[0].header['CAMERA'],h[0].header['CCD']
                c0,r0=h[1].header['1CRV5P'],h[1].header['2CRV5P']
                np.savez(f+'.part.npz',t=t2,f=f2,q=q2,wcs=w,exp=exp,cam=cam,ccd=ccd,kind='tpf',c0=c0,r0=r0)
            else:
                r=ses().get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',params=dict(ra=ra,dec=dec,y=13,x=13,sector=s),timeout=400)
                if r.status_code!=200: raise IOError(r.status_code)
                z=zipfile.ZipFile(io.BytesIO(r.content)); n=[x for x in z.namelist() if x.endswith('.fits')][0]
                h=fits.open(io.BytesIO(z.read(n))); d=h[1].data
                w=h[2].header.tostring(); cam,ccd=h[1].header['CAMERA'],h[1].header['CCD']
                t=np.array(d['TIME'],float); exp=float(np.nanmedian(np.diff(t))*86400)
                np.savez(f+'.part.npz',t=t,f=np.array(d['FLUX'],np.float32),q=np.array(d['QUALITY'],np.int32),wcs=w,exp=exp,cam=cam,ccd=ccd,kind='ffi',c0=h[1].header['1CRV5P'],r0=h[1].header['2CRV5P'])
            os.replace(f+'.part.npz',f); return f,'ok'
        except Exception as e:
            err=repr(e)[:120]; time.sleep(3*(k+1))
    return f,'FAIL '+err
if __name__=='__main__':
    P={}
    for tic in L.drop_duplicates('tic').tic: P[int(tic)]=choose(int(tic),FAINT.get(int(tic),NMAX))
    old=json.load(open(B+'picks.json')) if os.path.exists(B+'picks.json') else {}
    json.dump({str(k):sorted(set(v)|set(old.get(str(k),[]))) for k,v in P.items()},open(B+'picks.json','w'))
    jobs=[]
    for r in L.drop_duplicates('tic').itertuples():
        for s in P[r.tic]: jobs.append((int(r.tic),s,r.ra_2016,r.dec_2016))
    print(len(jobs),'cutouts'); t0=time.time(); n=0
    with ThreadPoolExecutor(8) as ex:
        for f,m in ex.map(fetch,jobs):
            n+=1
            if m!='ok' or n%10==0: print(n,os.path.basename(f),m,round(time.time()-t0),flush=True)
    print('done',time.time()-t0)
