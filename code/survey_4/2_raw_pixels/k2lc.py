# K2 light-curve readers: EVEREST v2, K2SFF, official PDCSAP (S3). Range requests keep downloads small.
import requests,threading,time,numpy as np
loc=threading.local()
def sess():
    if not hasattr(loc,'s'):
        loc.s=requests.Session(); a=requests.adapters.HTTPAdapter(pool_connections=4,pool_maxsize=4,max_retries=1); loc.s.mount('https://',a)
    return loc.s
def get(u,rng=None,n=4):
    h={'Range':f'bytes=0-{rng-1}'} if rng else {}
    for k in range(n):
        try:
            r=sess().get(u,headers=h,timeout=60)
            if r.status_code in(200,206): return r.content
            if r.status_code in(404,403): return None
        except Exception: pass
        time.sleep(0.7+1.5*k)
    return None
def hdr(b,p):
    h={}
    while p<len(b):
        blk=b[p:p+2880]; p+=2880
        for i in range(0,len(blk),80):
            c=blk[i:i+80]; k=c[:8].rstrip().decode('ascii','replace')
            if k=='END': return h,p
            if c[8:10]==b'= ':
                v=c[10:].decode('ascii','replace')
                if v.lstrip().startswith("'"):
                    v=v.lstrip()[1:]; v=v[:v.find("'")].strip()
                else: v=v.split('/')[0].strip()
                h[k]=v
    return h,p
SZ={'D':8,'E':4,'J':4,'K':8,'I':2,'B':1,'L':1}; TY={'D':'>f8','E':'>f4','J':'>i4','K':'>i8','I':'>i2','B':'u1','L':'u1'}
def table(b,p):
    h,p=hdr(b,p); nr=int(h['NAXIS1']); n=int(h['NAXIS2']); nf=int(h['TFIELDS']); off=0; nm=[];fm=[];of=[]
    for i in range(1,nf+1):
        f=h[f'TFORM{i}']; rep=int(f[:-1] or 1); c=f[-1]
        if rep==1 and c in TY: nm.append(h[f'TTYPE{i}']);fm.append(TY[c]);of.append(off)
        off+=rep*SZ.get(c,1)
    need=p+nr*n
    if len(b)<need: return None,h,need
    return np.frombuffer(b,dtype=np.dtype({'names':nm,'formats':fm,'offsets':of,'itemsize':nr}),count=n,offset=p),h,need
def two(c): return f'{int(c):02d}'
def u_ev(e,c): e=str(e); return f'https://archive.stsci.edu/hlsps/everest/v2/c{two(c)}/{e[:4]}00000/{e[4:]}/hlsp_everest_k2_llc_{e}-c{two(c)}_kepler_v2.0_lc.fits'
def u_sf(e,c): e=str(e); return f'https://archive.stsci.edu/hlsps/k2sff/c{two(c)}/{e[:4]}00000/{e[4:]}/hlsp_k2sff_k2_lightcurve_{e}-c{two(c)}_kepler_v1_llc.fits'
def u_pd(e,c): e=str(e); return f'https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/c{int(c)}/{e[:4]}00000/{e[4:6]}000/ktwo{e}-c{two(c)}_llc.fits'
def u_tp(e,c): e=str(e); return f'https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c{int(c)}/{e[:4]}00000/{e[4:6]}000/ktwo{e}-c{two(c)}_lpd-targ.fits.gz'
def read(u,rng):
    b=get(u,rng)
    if b is None: return None,None,None
    h0,p=hdr(b,0); a,h1,need=table(b,p)
    if a is None:
        b=get(u,need+2880)
        if b is None: return None,None,None
        h0,p=hdr(b,0); a,h1,need=table(b,p)
    return a,h0,h1
def everest(e,c): return read(u_ev(e,c),560000)
def k2sff(e,c): return read(u_sf(e,c),260000)
def pdc(e,c): return read(u_pd(e,c),None)
