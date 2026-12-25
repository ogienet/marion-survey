from lib import *
import sys, json, time
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RNG=np.random.default_rng(20261223)
THRP=12*CAD

def sff(e,c,ext=1):
    h=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits'); d=h[ext].data
    g=(d['MOVING']==0)&np.isfinite(d['FCOR'])&np.isfinite(d['T'])
    return np.array(d['T'][g],float),np.array(d['FCOR'][g],float),np.array(d['ARCLENGTH'][g],float),np.array(d['FRAW'][g],float)

def in_dips(t,sigs,pad):
    m=np.zeros(len(t),bool)
    for P,T0,dur in sigs:
        ph=(t-T0+P/2)%P-P/2; m|=np.abs(ph)<dur/2*1.0+pad
    return m

def nullscan(lcs,P,T0,dur,ref=0.03,step=0.005):
    """same period, shifted clocks. unrefined & refined (+-ref) depth and z"""
    ex=max(dur,1.5/24)+ref+0.01
    ph=np.arange(ex,P-ex,max(dur/2,0.02)); off=np.arange(-ref,ref+1e-9,step)
    d0,e0,n0=clock_fast(lcs,P,T0+ph)
    G=(T0+ph[:,None]+off).ravel(); d,er,n=clock_fast(lcs,P,G); z=(d/er).reshape(len(ph),-1); z=np.where(np.isfinite(z),z,-99); j=z.argmax(1)
    zr=z.max(1); dr=d.reshape(len(ph),-1)[np.arange(len(ph)),j]
    c0=clock_fast(lcs,P,T0); cr=clock_fast(lcs,P,T0+off); k=np.argmax(np.nan_to_num(cr[0]/cr[1],nan=-99))
    return dict(ph=ph,d0=d0,e0=e0,zr=zr,dr=dr,claim=(float(c0[0][0]),float(c0[1][0]),int(c0[2][0])),claimr=(float(cr[0][k]),float(cr[1][k]),float(off[k])))

def randclocks(lcs,P,T0,dur,n=3000,ref=0.03,step=0.0075):
    """random other clocks: period within +-12 %, any phase; same refinement; returns refined z and unrefined z"""
    off=np.arange(-ref,ref+1e-9,step); zr=np.zeros(n); z0=np.zeros(n); m=0
    tmin=lcs[0].tc[0]
    while m<n:
        P1=P*(1+RNG.uniform(-0.12,0.12)); T1=T0+RNG.uniform(0,P1)
        # skip clocks that share more than one dip with the claimed one
        sh=0
        for o in lcs:
            k,tk=events(P1,T1,o.tc[0],o.tc[-1]); ph=(tk-T0+P/2)%P-P/2; sh+=(np.abs(ph)<dur+ref).sum()
        if sh>0: continue
        d,e,_=clock_fast(lcs,P1,T1+off); z=d/e
        if not np.isfinite(z).any(): continue
        zr[m]=np.nanmax(z); z0[m]=z[len(off)//2]; m+=1
    return zr,z0

def scene(o,stars,cx,cy,rmax=99):
    """fit the median image with gaussians (core+wing, common shape) at the Gaia positions + shift + const"""
    im=o.img; ok=o.val&np.isfinite(im); yy,xx=np.mgrid[0:im.shape[0],0:im.shape[1]]
    X=stars.px.values; Y=stars.py.values; Fg=10**(-0.4*(stars.phot_rp_mean_mag.fillna(stars.phot_g_mean_mag-0.8).values-stars.rp0.values[0]))
    sub=(np.arange(3)-1)/3.
    def psf(x0,y0,p):
        sx,sy,rho,fw,kw=p; out=np.zeros(im.shape)
        for a in sub:
            for b in sub:
                dx=xx+a-x0; dy=yy+b-y0
                u=((dx/sx)**2-2*rho*dx*dy/sx/sy+(dy/sy)**2)/(1-rho**2)
                out+=np.exp(-u/2)*(1-fw)+fw*np.exp(-u/2/kw**2)/kw**2
        return out/9/(2*np.pi*sx*sy*np.sqrt(1-rho**2))
    tot=np.nansum(np.where((xx-cx)**2+(yy-cy)**2<9,im,0))
    sg=np.sqrt(np.clip(im,0,None)*0.05**2*np.clip(im,0,None)+ (0.004*np.nanmax(im[(xx-cx)**2+(yy-cy)**2<9]))**2)
    main=np.argmin((X-X[0])**2+(Y-Y[0])**2)  # row 0 = target
    # free amplitude for the target and stars within 2.5 mag; the rest tied to Gaia RP flux ratio to the target
    free=[0]+[i for i in range(1,len(X)) if Fg[i]>0.1*1 and 0<=X[i]<im.shape[1] and 0<=Y[i]<im.shape[0]][:8]
    tied=[i for i in range(len(X)) if i not in free and Fg[i]>0.002]
    def model(p,full=False):
        dx,dy=p[:2]; sh=(np.exp(p[2]),np.exp(p[3]),np.tanh(p[4]),1/(1+np.exp(-p[5])),2.2)
        PS=[psf(X[i]+dx,Y[i]+dy,sh) for i in free]
        T=np.zeros(im.shape)
        for i in tied[:60]:
            if -3<X[i]<im.shape[1]+3 and -3<Y[i]<im.shape[0]+3: T+=Fg[i]*psf(X[i]+dx,Y[i]+dy,sh)
        PS[0]=PS[0]+T
        M=np.c_[[q[ok] for q in PS]+[np.ones(ok.sum())]].T/sg[ok][:,None]
        co,*_=np.linalg.lstsq(M,im[ok]/sg[ok],rcond=None)
        if full: return co,sh,PS
        return (M@co-im[ok]/sg[ok])
    best=None
    # FIX: the light centre belongs to the brightest star of a blend, not to the listed one; start from the shift of the light centre against the Gaia-weighted centre, and also from no shift
    d2=(X-cx)**2+(Y-cy)**2; k=d2<2.6**2; wF=np.where(k,Fg,0)*np.exp(-d2/2/1.2**2)
    sh0=(cx-(wF*X).sum()/wF.sum(),cy-(wF*Y).sum()/wF.sum()) if wF.sum()>0 else (0.,0.)
    st=[(float(np.clip(sh0[0],-1.2,1.2)),float(np.clip(sh0[1],-1.2,1.2)))]
    if np.hypot(*st[0])>0.25: st.append((0.,0.))
    for a0,b0 in st:
      for s0 in (0.55,0.8):
        r=least_squares(model,[a0,b0,np.log(s0),np.log(s0),0.,-1.5],bounds=([-1.8,-1.8,np.log(.3),np.log(.3),-1.5,-5],[1.8,1.8,np.log(2.5),np.log(2.5),1.5,2]),max_nfev=60,loss='soft_l1')
        if best is None or r.cost<best.cost: best=r
    co,sh,PS=model(best.x,True)
    return dict(shift=best.x[:2],shape=sh,co=co,free=free,psf=lambda x,y:psf(x,y,sh),x0=X[0]+best.x[0],y0=Y[0]+best.x[1],Fg=Fg)

def gaia_px(o,e,epoch):
    fn=f'{B}data/gaia/{e}.csv'; dt=epoch-2016.0
    if not os.path.exists(fn):
        kp0=o.p.get('KEPMAG') or 15; g=pd.DataFrame([dict(source_id=0,ra=o.p['RA_OBJ'],dec=o.p['DEC_OBJ'],parallax=np.nan,parallax_error=np.nan,pmra=0.,pmdec=0.,phot_g_mean_mag=kp0,phot_bp_mean_mag=kp0,phot_rp_mean_mag=kp0-.7,ruwe=np.nan,radial_velocity=np.nan)])
    else: g=pd.read_csv(fn)
    ra=g.ra+g.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(g.dec)); de=g.dec+g.pmdec.fillna(0)*dt/3.6e6
    ra0,de0=o.p['RA_OBJ'],o.p['DEC_OBJ']; 
    g['sep0']=np.hypot((g.ra-ra0)*np.cos(np.radians(de0)),g.dec-de0)*3600
    P=o.wcs.all_world2pix(np.c_[ra,de],0); g['px']=P[:,0]; g['py']=P[:,1]
    # target: brightest-ish star close to the catalogue position with Kp-like magnitude
    kp=o.p.get('KEPMAG') or 15
    cand=g[(g.sep0<6)]; cost=cand.sep0/3+np.abs(cand.phot_g_mean_mag-kp)*1.0
    i=cost.idxmin(); g['tgt']=False; g.loc[i,'tgt']=True
    g=pd.concat([g[g.tgt],g[~g.tgt].sort_values('phot_g_mean_mag')]).reset_index(drop=True)
    g['rp0']=g.phot_rp_mean_mag.fillna(g.phot_g_mean_mag-0.8).iloc[0]
    g['sep']=np.hypot((g.ra-g.ra[0])*np.cos(np.radians(de0)),g.dec-g.dec[0])*3600
    return g
EPOCH={0:2014.35,2:2014.75,7:2015.9,102:2016.65,10:2016.65,8:2016.1,1:2014.55,14:2017.5,15:2017.75,3:2014.95,4:2015.2,5:2015.4,6:2015.6,111:2016.75,112:2016.85,12:2017.05,13:2017.3,16:2018.0,17:2018.25,18:2018.45}
