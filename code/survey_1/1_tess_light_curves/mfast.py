# Marion Survey: fast maker of light curves from the raw TESS image cubes (cloud side)
# usage: mfast.py <plan.parquet> <stars.parquet> <out folder> <threads>      start several; each takes the next free sector
import os, sys, time, threading, ctypes, numpy as np, pandas as pd, urllib3, warnings
import concurrent.futures as cf
warnings.filterwarnings('ignore'); D=os.path.dirname(os.path.abspath(__file__))+os.sep; sys.path.insert(0,D); import mdata as X
Q=ctypes.CDLL(D+'pix.so'); fp=X.fp; ip=ctypes.POINTER(ctypes.c_int); cpp=ctypes.POINTER(ctypes.c_char_p)
Q.starsec.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,cpp,ip,ctypes.c_int,ctypes.c_int,ctypes.c_float,ctypes.c_float,fp,ctypes.c_float,ctypes.c_float,ctypes.c_float,fp,fp,fp]
Q.colstat.argtypes=[ctypes.c_int,ctypes.c_int,fp,ip,fp,fp]; Q.colstat.restype=None
P_=lambda a,t:a.ctypes.data_as(t)
def pool(n):
    px=os.environ.get('HTTPS_PROXY'); ca=os.environ.get('SSL_CERT_FILE'); kw=dict(num_pools=4,maxsize=n,block=False,retries=False,timeout=urllib3.Timeout(connect=20,read=60),ca_certs=ca)
    return urllib3.ProxyManager(px,**kw) if px else urllib3.PoolManager(**kw)
HP=None; nbyte=[0]
def rng(u,a,b,n=6):
    for k in range(n):
        try:
            r=HP.request('GET',u,headers={'Range':f'bytes={a}-{b-1}'},preload_content=True)
            if r.status==206 and len(r.data)==b-a: nbyte[0]+=b-a; return r.data
            if r.status in (403,404,416): return None
        except Exception: pass
        time.sleep(.3+1.2*k)
    return None
from scipy.special import ndtr
def prf(ny,nx,x,y,s=0.80,w=0.12,s2=1.7):
    c=np.arange(nx+1)-.5-x; r=np.arange(ny+1)-.5-y; g=lambda sg: np.outer(np.diff(ndtr(r/sg)),np.diff(ndtr(c/sg))); return ((1-w)*g(s)+w*g(s2)).astype('f4')
def prep(T):
    """time steps of one detector: which 10-minute (or 30-minute) step each frame belongs to"""
    t=T['t']; good=np.isfinite(t)&((T['q']&X.BAD)==0)&(t>0)
    if good.sum()<200: T['bin']=None; return
    cad=np.median(np.diff(t[good][:400])); dt=1800/86400. if cad>0.015 else X.DT; t0=t[good][0]; b=np.full(T['nt'],-1,'i4'); b[good]=np.rint((t[good]-t0)/dt).astype('i4'); T.update(bin=np.ascontiguousarray(b),n=int(b.max()+1),need=2 if cad<0.005 else 1,t0=float(t0),dt=float(dt))
HW=5; HH=2
def one(a):
    tid,T,x,y,km,tm=a
    try:
        if T['bin'] is None: return tid,None
        nt=T['nt']; n=2*HW+1; c=int(np.clip(round(x),HW+44,T['nc']-45-HW)); r=int(np.clip(round(y),HH,T['nr']-31-HH)); raw=[]
        for rr in range(r-HH,r+HH+1):
            o=T['off']+((rr*T['nc']+c-HW)*nt)*8; b=rng(T['u'],o,o+n*nt*8)
            if b is None: return tid,'download'
            raw.append(b)
        cx,cy=x-(c-HW),y-(r-HH); pr=np.ascontiguousarray(prf(2*HH+1,n,cx,cy)); N=T['n']; res=np.empty(N,'f4'); sig=np.empty(N,'f4'); inf=np.zeros(9,'f4')
        rc=Q.starsec(2*HH+1,n,nt,(ctypes.c_char_p*(2*HH+1))(*raw),P_(T['bin'],ip),N,T['need'],cx,cy,P_(pr,fp),10**(-0.4*(tm-20.44)),T['dt'],km,P_(res,fp),P_(sig,fp),P_(inf,fp))
        return (tid,None) if rc else (tid,(T['t0'],T['dt'],N,res,sig,inf))
    except Exception as e: return tid,repr(e)[:120]
def common(R,C):
    """steps where a whole detector is noisier than usual count for less"""
    nd=0; T0=np.array([r[1] for r in R]); n=np.array([r[3] for r in R])
    for c in np.unique(C):
        k=np.where(C==c)[0]
        if len(k)<14: continue
        k0=k if len(k)<=300 else k[np.linspace(0,len(k)-1,300).astype(int)]; N=int(n[k].max()); Z=np.full((len(k0),N),1e9,'f4')
        for a,i in enumerate(k0): g=R[i][5]>0; Z[a,:n[i]][g]=(R[i][4]/np.maximum(R[i][5],1e-9))[g]
        cnt=np.zeros(N,'i4'); M=np.zeros(N,'f4'); sd=np.zeros(N,'f4'); Q.colstat(len(k0),N,P_(Z,fp),P_(cnt,ip),P_(M,fp),P_(sd,fp)); sd=np.where(cnt>=12,sd,1.); M=np.where(cnt>=12,M,0.); e=1.25/np.sqrt(np.maximum(cnt,1)); sd=np.where(sd>1+2.2*e,sd,1); m2=np.where(np.abs(M)>3*e,(M/.45)**2,0); fac=np.sqrt(sd**2*(1+m2)); fac=np.where((sd>2.5)|(np.abs(M)>1.2),0,fac).astype('f4'); nd+=int((fac!=1).sum())
        for i in k: R[i][5][:]*=fac[:n[i]]
    return nd
def save(f,R,C,tm):
    nd=common(R,C); n=np.array([r[3] for r in R]); off=np.concatenate([[0],np.cumsum(n)]).astype('i8'); v=np.concatenate([r[5] for r in R]); r=np.concatenate([x[4] for x in R]); med=np.array([np.median(x[5][x[5]>0]) if (x[5]>0).any() else 1. for x in R]); step=np.maximum(2e-5,med/12).astype('f4')
    q=np.clip(np.rint(r/np.repeat(step,n)),-32767,32767).astype('<i2'); q[v<=0]=0; code=np.where(v>0,np.clip(1+np.rint(40*np.log10(np.maximum(v,1e-9)/5e-5)),1,255),0).astype('u1'); b=q.view('u1').reshape(-1,2)
    t=f+'.tmp.npz'; np.savez_compressed(t,lo=b[:,0],hi=b[:,1],code=code,tid=np.array([x[0] for x in R]),t0=np.array([x[1] for x in R]),dt=np.array([x[2] for x in R]),n=n,off=off,cc=C,crowd=np.array([1/x[6][8] for x in R],'f4'),tmag=tm.astype('f4'),step=step,info=np.array([x[6] for x in R],'f4')); os.replace(t,f); return nd
def run(planf,starf,out,nthr):
    global HP
    HP=pool(nthr); P=pd.read_parquet(planf); g=pd.read_parquet(starf,columns=['tid','T','kmin']).set_index('tid'); os.makedirs(out,exist_ok=True); size=P.groupby('s').size(); wt={s:v*(1 if s<27 else 2 if s<56 else 6) for s,v in size.items()}
    for s in sorted(wt,key=lambda s:-wt[s]):
        f=f'{out}{os.sep}s{s:03d}.npz'
        if os.path.exists(f): continue
        try: os.close(os.open(f+'.lock',os.O_CREAT|os.O_EXCL))
        except FileExistsError: continue
        q=P[P.s==s].sort_values(['cam','ccd','y','x']); t0=time.time(); b0=nbyte[0]; TT={}
        for c,k in set(zip(q.cam,q.ccd)):
            T=X.table(int(s),int(c),int(k))
            if T is not None: prep(T); TT[(c,k)]=T
        q=q[[(c,k) in TT for c,k in zip(q.cam,q.ccd)]]; km=g.kmin.reindex(q.tid).values; tm=g['T'].reindex(q.tid).values; J=[(int(a),TT[(b,c)],float(x),float(y),float(u),float(v)) for a,b,c,x,y,u,v in zip(q.tid,q.cam,q.ccd,q.x,q.y,km,tm)]
        with cf.ThreadPoolExecutor(nthr) as ex: Y=list(ex.map(one,J,chunksize=1))
        err=[x[1] for x in Y if isinstance(x[1],str)]; m=np.array([isinstance(x[1],tuple) for x in Y],bool); R=[(x[0],)+x[1] for x in Y if isinstance(x[1],tuple)]; nd=0
        if R: nd=save(f,R,(q.cam.values.astype(int)*10+q.ccd.values)[m],tm[m])
        os.remove(f+'.lock'); dt=time.time()-t0; print(f'sector {s}: {len(R)}/{len(J)} stars, {dt:.0f} s, {(nbyte[0]-b0)/1e6/dt:.0f} MB/s, median noise {np.median([x[6][0] for x in R])*1e6 if R else 0:.0f} ppm, down-weighted {nd}, errors {len(err)} {err[:1]}',flush=True)
    print('no sector left',flush=True)
if __name__=='__main__': run(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]))
