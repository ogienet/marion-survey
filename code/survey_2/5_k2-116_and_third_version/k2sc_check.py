# Marion Survey, Data Release 2: the third version of the light (K2SC, Aigrain et al. 2016), which played no part in the search.
# Fetches the K2SC light curve of each K2 candidate (campaigns 3 to 8 and 10), measures every dip at our clock, and searches the light blind.
# KP is k2pipe.py (folder 1_light_curves_and_search); smp and GR give the size and mass of each star.
import os,io,time,numpy as np,pandas as pd,requests
from astropy.io import fits as pf
from concurrent.futures import ThreadPoolExecutor
import k2pipe as KP
KSC='k2sc/'; mad=lambda a:1.4826*np.nanmedian(np.abs(a-np.nanmedian(a)))
def get_(u,to=40):
    try:
        r=requests.get(u,timeout=to); return r.status_code,r.content
    except Exception as z: return type(z).__name__,b''

def scget(e,c):
    f=KSC+f'{e}_{c}.npz'
    if os.path.exists(f): return f
    if os.path.exists(f+'.no'): return None
    u=f'https://archive.stsci.edu/hlsps/k2sc/v2/c{int(c):02d}/{str(e)[:4]}00000/hlsp_k2sc_k2_llc_{e}-c{int(c):02d}_kepler_v2_lc.fits'
    for k in range(3):
        s,b=get_(u,60)
        if s==200:
            hh=pf.open(io.BytesIO(b)); d=hh[1].data; np.savez_compressed(f,t=np.asarray(d['time'],float),f=np.asarray(d['flux'],float),m=np.asarray(d['mflags']).astype('i2'),q=np.asarray(d['quality']).astype('i4'),tt=np.asarray(d['trtime'],float)); return f
        if s==404: open(f+'.no','w').write('404'); return None
        time.sleep(1.5)
    return str(s)

def sclc(e):
    fs=[f for c in (3,4,5,6,7,8,10,101,102) for f in [KSC+f'{e}_{c}.npz'] if os.path.exists(f)]; T,R,W_=[],[],[]
    for f in fs:
        z=np.load(f); ok=np.isfinite(z['t'])&np.isfinite(z['f']); t,r,m=z['t'][ok],z['f'][ok]/np.nanmedian(z['f'])-1,z['m'][ok]; s=mad(np.diff(r))/1.414; s2=mad(r); s=max(s,s2*.8)
        bad=(m>0)&(r>0)|(r>4*s)|((m&1)>0); T.append(t); R.append(r); W_.append(np.where(bad,0,1/s**2))
    return (np.concatenate(T),np.concatenate(R),np.concatenate(W_)) if T else None

def star_(e): return smp[GR[e]].loc[e]

def sctest(e,sigs,others=()):
    """sigs: list of (P,T0 BKJD,dur d); each measured with the others cut out; then a blind search with nothing and with the others cut"""
    L_=sclc(e); 
    if L_ is None: return None
    x=star_(e); al=list(sigs)+list(others); out=[]
    for i,(P,T0,du) in enumerate(sigs):
        lc=KP.LCurve(*L_,x.R,x.M)
        for j,(P2,T2,d2) in enumerate(al):
            if j!=i: lc.mask(P2,T2-lc.tref,d2)
        s=lc.stats(P,T0-lc.tref,du); gS,gP,gT,gW,gD=lc.search(pmin=.4,pmax=42.); pk=KP.peaks(gS,gP,n=60,sep=.004); hit=[k for k,q in enumerate(pk) if abs(gP[q]/P-1)<.004]
        flip=KP.LCurve(L_[0],-L_[1],np.where(L_[1]<-4*mad(L_[1]),0,L_[2]),x.R,x.M); [flip.mask(P2,T2-flip.tref,d2) for j,(P2,T2,d2) in enumerate(al) if j!=i]; up=float(flip.search(pmin=.4,pmax=42.)[0].max())
        out.append(dict(epic=e,P=P,depth=round(s['depth']*1e6) if s else None,S=round(s['S'],1) if s else None,dips=f"{s['npos']}/{s['ntr']}" if s else '',rank=hit[0]+1 if hit else None,Sblind=round(float(gS[pk[hit[0]]]),1) if hit else None,best=round(float(gS[pk[0]]),1),bestP=round(float(gP[pk[0]]),4),flip=round(up,1)))
    return out

def scref(e,sigs,others=()):
    L_=sclc(e); x=star_(e); al=list(sigs)+list(others); out=[]
    for i,(P,T0,du) in enumerate(sigs):
        lc=KP.LCurve(*L_,x.R,x.M)
        for j,(P2,T2,d2) in enumerate(al):
            if j!=i: lc.mask(P2,T2-lc.tref,d2)
        tm=np.median(lc.t[lc.w>0]) if hasattr(lc,'w') else np.median(lc.t); k=round((tm-(T0-lc.tref))/P); T=T0-lc.tref+k*P; b=lc.refine(P,T,du,nit=1); s=lc.stats(b[1],b[2],b[3]); out.append((round(b[1],4),round((b[2]-T)*24,1),round(b[3]*24,1),round(s['depth']*1e6),round(b[0],1),f"{s['npos']}/{s['ntr']}"))
    return out

def scall(LL):
    out=[]
    for e,g in LL.groupby('id'):
        if sclc(int(e)) is None: continue
        T_=[(float(r.P),float(r.T0)-2454833 if r.T0>2e6 else float(r.T0),float(r.dur)/24) for r in g.itertuples()]; ot=[(4.65569,2146.949,1.4/24)] if e==206119924 else []
        a=scref(int(e),T_,ot); b=sctest(int(e),T_,ot)
        for q,s,r in zip(a,b,g.itertuples()): out.append(dict(name=r.name,release=int(r.rel),EPIC=int(e),period_d=round(r.P,5),depth_ppm=r.depth,depth_k2sc_ppm=q[3],sigma_k2sc=q[4],dips_positive=q[5],rank_in_blind_search=s['rank'],blind_sigma=s['Sblind'],best_noise_upside_down=s['flip']))
    return pd.DataFrame(out)
