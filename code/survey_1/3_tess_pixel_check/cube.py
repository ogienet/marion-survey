# Marion Survey: light curves straight from the raw TESS image cubes (public store), for sectors with no ready-made light curves
import os, sys, io, time, threading, numpy as np, requests, warnings
sys.path.insert(0,'/home/claude/marion/code'); import lc
from astropy.io import fits; from astropy.wcs import WCS
import concurrent.futures as cf
warnings.filterwarnings('ignore')
B='https://stpubdata.s3.amazonaws.com/tess/public/mast/'; CD='/home/claude/marion/cube/'; loc=threading.local()
def S():
    if not hasattr(loc,'s'):
        loc.s=requests.Session(); loc.s.mount('https://',requests.adapters.HTTPAdapter(pool_connections=2,pool_maxsize=2,max_retries=2))
    return loc.s
def rng(u,a,b,n=5):
    for k in range(n):
        try:
            r=S().get(u,headers={'Range':f'bytes={a}-{b-1}'},timeout=60)
            if r.status_code==206 and len(r.content)==b-a: return r.content
            if r.status_code in (403,404,416): return None
        except Exception: pass
        time.sleep(.5+1.5*k)
    return None
K=['RADESYS','EQUINOX','WCSAXES','CTYPE1','CTYPE2','CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2','A_ORDER','B_ORDER']+[f'{x}_{i}_{j}' for x in 'AB' for i in range(5) for j in range(5) if 2<=i+j<=4]
def table(s,cam,ccd):
    """times, quality, sky map and byte layout of one detector in one sector"""
    f=f'{CD}t_{s:04d}_{cam}_{ccd}.npz'
    if os.path.exists(f):
        z=np.load(f); return dict(u=str(z['u']),off=int(z['off']),nt=int(z['nt']),nc=int(z['nc']),nr=int(z['nr']),t=z['t'],q=z['q'],h=str(z['h']),bc=z['bc'])
    u=f'{B}tess-s{s:04d}-{cam}-{ccd}-cube.fits'; b=rng(u,0,2880*6)
    if b is None: return None
    p=2880
    while b[p:p+8]!=b'XTENSION': p+=2880
    e=p
    while b'END     ' not in [b[e+i:e+i+8] for i in range(0,2880,80)]: e+=2880
    H=fits.Header.fromstring(b[p:e+2880].decode('ascii','replace')); nt,nc,nr=H['NAXIS2'],H['NAXIS3'],H['NAXIS4']; off=e+2880; end=off+((nt*nc*nr*8+2879)//2880)*2880
    size=int(S().head(u,timeout=60).headers['Content-Length']); tb=rng(u,end,size); T=fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode().ljust(2880)+tb))[1]; d=T.data; t=0.5*(np.array(d['TSTART'],'f8')+np.array(d['TSTOP'],'f8')); q=np.array(d['DQUALITY'],'i4'); bc=np.array(d['BARYCORR'],'f8')
    good=np.where((q==0)&np.isfinite(t)&(t>0))[0]; m=good[len(good)//2]; h=fits.Header(); h['NAXIS']=2; h['NAXIS1']=nc; h['NAXIS2']=nr
    for k in K:
        if k in T.columns.names:
            v=d[k][m]
            if isinstance(v,(str,np.str_)): h[k]=str(v).strip()
            elif np.isfinite(v): h[k]=int(v) if k in('WCSAXES','A_ORDER','B_ORDER') else float(v)
    hs=h.tostring(); np.savez_compressed(f,u=u,off=off,nt=nt,nc=nc,nr=nr,t=t,q=q,h=hs,bc=bc); return dict(u=u,off=off,nt=nt,nc=nc,nr=nr,t=t,q=q,h=hs,bc=bc)
def wcs(T): return WCS(fits.Header.fromstring(T['h']))
def pixels(T,x,y,hw=4,hh=4):
    """flux cube (time,row,col) around 0-based pixel position; each row is one contiguous read"""
    c=int(np.clip(round(x),hw+44,T['nc']-45-hw)); r=int(np.clip(round(y),hh,T['nr']-31-hh)); nt=T['nt']; n=2*hw+1; out=np.empty((nt,2*hh+1,n),'f4')
    for j,rr in enumerate(range(r-hh,r+hh+1)):
        a=T['off']+((rr*T['nc']+c-hw)*nt)*8; b=rng(T['u'],a,a+n*nt*8)
        if b is None: return None
        out[:,j,:]=np.frombuffer(b,'>f4').reshape(n,nt,2)[:,:,0].T
    return out,(x-(c-hw),y-(r-hh))
def cutdict(T,x,y,s,cam,ccd,hw=4,hh=4):
    p=pixels(T,x,y,hw,hh)
    if p is None: return None
    f,xy=p; return dict(t=T['t'],f=f,q=T['q'],xy=np.array(xy),wh='',cam=cam,ccd=ccd,s=s)
TC={}; TL=threading.Lock()
def tab(s,cam,ccd):
    k=(s,cam,ccd)
    with TL:
        if k in TC: return TC[k]
    t=table(s,cam,ccd); w=wcs(t) if t else None
    with TL:
        if len(TC)>60: TC.pop(next(iter(TC)))
        TC[k]=(t,w)
    return t,w
def cutout(ra,dec,s,cam,ccd,half=5):
    """same content as an archive cutout (time, flux cube, quality, star position, local sky map) read straight from the cube"""
    T,w=tab(s,cam,ccd)
    if T is None: return None
    x,y=w.all_world2pix([[ra,dec]],0)[0]
    if not(44+half<=x<2092-half and half<=y<2048-half): return None
    nt=T['nt']; c=int(round(x)); r=int(round(y)); n=2*half+1; out=np.empty((nt,n,n),'f4')
    for j in range(n):
        a=T['off']+(((r-half+j)*T['nc']+c-half)*nt)*8; b=rng(T['u'],a,a+n*nt*8)
        if b is None: return None
        out[:,j,:]=np.frombuffer(b,'>f4').reshape(n,nt,2)[:,:,0].T
    o=w.all_pix2world([[x,y],[x+1,y],[x,y+1]],0); cd=np.cos(np.radians(dec)); h=fits.Header(); h['WCSAXES']=2; h['CTYPE1']='RA---TAN'; h['CTYPE2']='DEC--TAN'; h['CRVAL1']=float(ra); h['CRVAL2']=float(dec); h['CRPIX1']=float(x-(c-half)+1); h['CRPIX2']=float(y-(r-half)+1)
    h['CD1_1']=float((o[1,0]-o[0,0])*cd); h['CD1_2']=float((o[2,0]-o[0,0])*cd); h['CD2_1']=float(o[1,1]-o[0,1]); h['CD2_2']=float(o[2,1]-o[0,1]); h['CUNIT1']='deg'; h['CUNIT2']='deg'
    return dict(t=T['t'],f=out,q=T['q'],xy=np.array([x-(c-half),y-(r-half)]),wh=h.tostring(),cam=cam,ccd=ccd,s=s)

def pixrows(T,x,y,hw=6,hh=2):
    """like pixels(), but kept as (pixel,time): much faster to read. returns array (rows*cols, nt), star position"""
    c=int(np.clip(round(x),hw+44,T['nc']-45-hw)); r=int(np.clip(round(y),hh,T['nr']-31-hh)); nt=T['nt']; n=2*hw+1; out=np.empty(((2*hh+1)*n,nt),'f4')
    for j,rr in enumerate(range(r-hh,r+hh+1)):
        a=T['off']+((rr*T['nc']+c-hw)*nt)*8; b=rng(T['u'],a,a+n*nt*8)
        if b is None: return None
        out[j*n:(j+1)*n]=np.frombuffer(b,'>f4')[::2].astype('f4').reshape(n,nt)
    return out,(x-(c-hw),y-(r-hh)),(2*hh+1,n)
