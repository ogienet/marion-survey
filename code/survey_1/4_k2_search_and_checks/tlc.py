# Marion Survey: fetch TESS-SPOC full-frame light curves and turn them into clean 10-minute series
import os, ctypes, threading, time, sys, numpy as np, requests
import concurrent.futures as cf
W='/home/claude/marion/'
L=ctypes.CDLL('/home/claude/marion/k2/code/mlib.so'); fp=ctypes.POINTER(ctypes.c_float); up=ctypes.POINTER(ctypes.c_ubyte)
L.clean.argtypes=[ctypes.c_int,fp,up,ctypes.c_float,ctypes.c_float,ctypes.c_float,fp,fp,fp]
DT=600.0/86400.0
S3='https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/'; AR='https://archive.stsci.edu/hlsps/tess-spoc/'
def url(t,s):
    t=f'{int(t):016d}'; return (S3 if s<=81 else AR)+f's{s:04d}/target/{t[0:4]}/{t[4:8]}/{t[8:12]}/{t[12:16]}/hlsp_tess-spoc_tess_phot_{t}-s{s:04d}_tess_v1_lc.fits'
loc=threading.local()
def sess():
    if not hasattr(loc,'s'):
        loc.s=requests.Session(); loc.s.mount('https://',requests.adapters.HTTPAdapter(pool_connections=2,pool_maxsize=2,max_retries=2))
    return loc.s
def fetch(u,n=4):
    for k in range(n):
        try:
            r=sess().get(u,timeout=60)
            if r.status_code==200: return r.content
            if r.status_code==404: return None
        except Exception: pass
        time.sleep(1+2*k)
    return None
SZ={'D':8,'E':4,'J':4,'K':8,'I':2,'B':1}; TY={'D':'>f8','E':'>f4','J':'>i4','K':'>i8','I':'>i2','B':'u1'}
def hdr(b,p):
    h={}
    while True:
        blk=b[p:p+2880]; p+=2880
        for i in range(0,2880,80):
            c=blk[i:i+80]; k=c[:8].rstrip().decode('ascii','replace')
            if k=='END': return h,p
            if c[8:10]==b'= ':
                v=c[10:].split(b' /')[0].strip().decode('ascii','replace'); h[k]=v
        if p>=len(b): return h,p
dcache={}
def parse(b):
    h0,p=hdr(b,0); h1,p=hdr(b,p); nr=int(h1['NAXIS1']); n=int(h1['NAXIS2']); nf=int(h1['TFIELDS'])
    key=(nr,nf)
    if key not in dcache:
        off=0; names=[];fm=[];ofs=[]
        for i in range(1,nf+1):
            f=h1[f'TFORM{i}'].strip("' "); rep=int(f[:-1] or 1); c=f[-1]; nm=h1[f'TTYPE{i}'].strip("' ")
            if rep==1: names.append(nm);fm.append(TY[c]);ofs.append(off)
            off+=rep*SZ[c]
        dcache[key]=np.dtype({'names':names,'formats':fm,'offsets':ofs,'itemsize':nr})
    a=np.frombuffer(b,dtype=dcache[key],count=n,offset=p)
    def fl(h,k):
        try: return float(h.get(k,'nan').strip("' "))
        except Exception: return np.nan
    return a,dict(cam=int(fl(h0,'CAMERA')),ccd=int(fl(h0,'CCD')),crowd=fl(h1,'CROWDSAP'),tmag=fl(h0,'TESSMAG'),flfr=fl(h1,'FLFRCSAP'))
BAD=1|2|4|8|16|32|128|512|1024|2048|16384   # attitude tweak, safe mode, coarse, Earth, Argabrightening, desat, manual, impulsive, cosmic, straylight, bad cal
def togrid(a,flux='PDCSAP_FLUX'):
    """normalised flux-1 on native grid (10 min, or 30 min for sectors 1-26)"""
    t=a['TIME'].astype('f8'); f=a[flux].astype('f8'); q=a['QUALITY']
    g=np.isfinite(t)&np.isfinite(f)&((q&BAD)==0)
    if g.sum()<200: return None
    cad=np.nanmedian(np.diff(t[np.isfinite(t)][:400]))
    dt=1800/86400. if cad>0.015 else DT
    t=t[g]; f=f[g]; med=np.median(f)
    if not med>0: return None
    f=f/med-1; t0=t[0]; i=np.rint((t-t0)/dt).astype(int); n=i[-1]+1
    if n>8000: return None
    if cad<0.005:  # 200-s data: average three per step, resisting single high points
        s=np.bincount(i,f,n); c=np.bincount(i,minlength=n); y=np.where(c>0,s/np.maximum(c,1),0); ok=c>=2
    else:
        y=np.zeros(n); y[i]=f; ok=np.zeros(n,bool); ok[i]=True
    return t0,dt,n,y.astype('f4'),ok
def clean(y,ok,dt,kmin,edge=0.09):
    n=len(y); y=np.ascontiguousarray(y,'f4'); o=np.ascontiguousarray(ok,'u1'); res=np.zeros(n,'f4'); w=np.zeros(n,'f4'); info=np.zeros(6,'f4')
    rc=L.clean(n,y.ctypes.data_as(fp),o.ctypes.data_as(up),dt,kmin,edge,res.ctypes.data_as(fp),w.ctypes.data_as(fp),info.ctypes.data_as(fp))
    return rc,res,w,info
def one(args):
    tid,s,kmin=args
    b=fetch(url(tid,s))
    if b is None: return tid,None
    try:
        a,m=parse(b); g=togrid(a)
        if g is None: return tid,None
        t0,dt,n,y,ok=g; rc,res,w,info=clean(y,ok,dt,kmin)
        if rc: return tid,None
        return tid,(t0,dt,n,res,w,info,m)
    except Exception as e: return tid,None
