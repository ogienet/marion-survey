# Marion Survey: independent look at a signal in the raw TESS pixels (MAST TESScut), every sector
import os, io, sys, json, time, zipfile, threading, numpy as np, requests, warnings
sys.path.insert(0,'/home/claude/marion/code'); import lc
from astropy.io import fits; from astropy.wcs import WCS
import concurrent.futures as cf
warnings.filterwarnings('ignore')
W='/home/claude/marion/'; CUT=W+'cut/'; os.makedirs(CUT,exist_ok=True)
API='https://mast.stsci.edu/tesscut/api/v0.1/'; NP=11
def getr(u,n=6,t=240):
    for k in range(n):
        try:
            r=lc.sess().get(u,timeout=t)
            if r.status_code==200: return r.content
            if r.status_code in (404,400): return None
        except Exception: pass
        time.sleep(2+4*k)
    return None
def sectors(ra,dec):
    b=getr(f'{API}sector?ra={ra}&dec={dec}&radius=0',t=60)
    return [] if b is None else sorted((int(x['sector']),int(x['camera']),int(x['ccd'])) for x in json.loads(b)['results'])
def cut(tid,ra,dec,s,np_=NP,cam=None,ccd=None):
    """cutout -> dict(time, flux cube, err, qual, wcs, cam, ccd). ra,dec at epoch of observation; raw cubes first, archive cutouts as the fallback"""
    f=f'{CUT}{tid}_s{s:04d}_{np_}.npz'
    if cam and s<1000:
        import cube
        try:
            c=cube.cutout(ra,dec,s,cam,ccd,np_//2)
            if c is not None: return c
        except Exception: pass
    if os.path.exists(f):
        z=np.load(f,allow_pickle=True); return dict(t=z['t'],f=z['f'],q=z['q'],xy=z['xy'],wh=str(z['wh']),cam=int(z['cam']),ccd=int(z['ccd']),s=s)
    b=getr(f'{API}astrocut?ra={ra:.6f}&dec={dec:.6f}&y={np_}&x={np_}&units=px&sector={s}')
    if b is None: return None
    try:
        zf=zipfile.ZipFile(io.BytesIO(b)); h=fits.open(io.BytesIO(zf.read([n for n in zf.namelist() if n.endswith('.fits')][0])))
        d=h[1].data; t=np.array(d['TIME'],'f8'); fl=np.array(d['FLUX'],'f4'); q=np.array(d['QUALITY'],'i4'); w=WCS(h[2].header); x,y=w.all_world2pix([[ra,dec]],0)[0]
        np.savez_compressed(f,t=t,f=fl,q=q,xy=np.array([x,y]),wh=h[2].header.tostring(),cam=h[0].header.get('CAMERA',0),ccd=h[0].header.get('CCD',0))
        return dict(t=t,f=fl,q=q,xy=np.array([x,y]),wh=h[2].header.tostring(),cam=h[0].header.get('CAMERA',0),ccd=h[0].header.get('CCD',0),s=s)
    except Exception as e: return None
def photometry(c,rad=1.6,weights=None):
    """background-subtracted aperture light curve on the 10-min or 30-min grid. returns t0,dt,n,y,ok, raw stack for images"""
    f=c['f']; t=c['t']; ny,nx=f.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; x,y=c['xy']; r=np.hypot(xx-x,yy-y); med=np.nanmedian(f[(c['q']==0)&np.isfinite(t)],0)
    ap=r<=rad
    if ap.sum()<3: ap=r<=2.0
    ring=(r>3.2); lev=np.nanpercentile(med[ring],55); bgp=ring&(med<=lev)
    if bgp.sum()<8: bgp=med<=np.nanpercentile(med,25)
    bg=np.nanmedian(f[:,bgp],1); fl=np.nansum(f[:,ap],1)-bg*ap.sum()
    g=np.isfinite(t)&np.isfinite(fl)&((c['q']&lc.BAD)==0)&(t>0)
    if g.sum()<200: return None
    tt=t[g]; ff=fl[g]; cad=np.median(np.diff(tt[:400])); dt=1800/86400. if cad>0.015 else lc.DT; m=np.median(ff)
    if not m>0: return None
    i=np.rint((tt-tt[0])/dt).astype(int); n=i[-1]+1; y_=ff/m-1
    if cad<0.005: s_=np.bincount(i,y_,n); k=np.bincount(i,minlength=n); Y=np.where(k>0,s_/np.maximum(k,1),0); ok=k>=2
    else: Y=np.zeros(n); Y[i]=y_; ok=np.zeros(n,bool); ok[i]=True
    return dict(t0=tt[0],dt=dt,n=n,y=Y.astype('f4'),ok=ok,med=m,g=g,ap=ap,bg=bg,medim=med)
def diffimage(c,P,T0,dur,keep=None):
    """mean out-of-transit minus in-transit image, with error, using windows next to each transit"""
    t=c['t']; g=np.isfinite(t)&((c['q']&lc.BAD)==0)&(t>0); f=c['f']; ph=(t-T0+P/2)%P-P/2; cyc=np.round((t-T0)/P).astype(int,copy=False) if False else np.floor((t-T0)/P+0.5)
    cad=np.nanmedian(np.diff(t[g][:400])); h=dur/2; win=min(max(2.2*dur,0.11),0.45*P); D=0;V=0;n=0;ntr=0
    for k in np.unique(cyc[g&(np.abs(ph)<h)]):
        a=g&(cyc==k)&(np.abs(ph)<max(h-0.3*cad,0.35*h)); b=g&(np.abs(t-(T0+k*P))<h+win)&(np.abs(t-(T0+k*P))>h+0.7*cad+0.06*dur)
        if keep is not None and not keep(T0+k*P): continue
        bl=b&(t<T0+k*P); br=b&(t>T0+k*P)
        if a.sum()<max(1,0.4*dur/cad) or bl.sum()<max(1,0.25*win/cad) or br.sum()<max(1,0.25*win/cad): continue
        A=f[a].mean(0); B=0.5*(f[bl].mean(0)+f[br].mean(0)); va=f[b].var(0)*(1/a.sum()+0.25/bl.sum()+0.25/br.sum())
        D=D+a.sum()*(B-A); V=V+a.sum()**2*va; n+=a.sum(); ntr+=1
    if ntr==0: return None
    return D/n,np.sqrt(V)/n,ntr,n
def prf(nx,x,y,s=0.80,w=0.12,s2=1.7):
    from scipy.special import erf
    yy,xx=np.mgrid[:nx,:nx].astype(float)
    def g(sg):
        a=0.5*(erf((xx+.5-x)/sg/2**.5)-erf((xx-.5-x)/sg/2**.5)); b=0.5*(erf((yy+.5-y)/sg/2**.5)-erf((yy-.5-y)/sg/2**.5)); return a*b
    return (1-w)*g(s)+w*g(s2)
def locate(D,E,xy,half=2.6):
    """fit one star image to the difference image: position offset (px) with errors, and chi2 against the fixed target position"""
    from scipy.optimize import least_squares
    nx=D.shape[0]; yy,xx=np.mgrid[:nx,:nx]; m=(np.hypot(xx-xy[0],yy-xy[1])<=half+0.9)&np.isfinite(D)&(E>0)
    def model(p): return p[2]*prf(nx,xy[0]+p[0],xy[1]+p[1])+p[3]
    def res(p): return ((D-model(p))/E)[m]
    A0=max(D[m].max(),1e-3)*4; best=None
    for dx in (-.6,0,.6):
        for dy in (-.6,0,.6):
            r=least_squares(res,[dx,dy,A0,0],bounds=([-4,-4,-np.inf,-np.inf],[4,4,np.inf,np.inf]))
            if best is None or r.cost<best.cost: best=r
    J=best.jac;
    try: cov=np.linalg.inv(J.T@J)
    except Exception: cov=np.full((4,4),np.nan)
    G=prf(nx,xy[0],xy[1])[m]; X=np.stack([G,np.ones(m.sum())],1)/E[m][:,None]; b=D[m]/E[m]; q,_,_,_=np.linalg.lstsq(X,b,rcond=None); c0=((b-X@q)**2).sum()
    rchi=max(1.,2*best.cost/max(m.sum()-4,1)); return dict(dx=best.x[0],dy=best.x[1],ex=np.sqrt(cov[0,0]*rchi),ey=np.sqrt(cov[1,1]*rchi),amp=best.x[2],eamp=np.sqrt(cov[2,2]*rchi),dchi=(c0-2*best.cost)/rchi,rchi=rchi)
def boxsnr(t0,dt,res,sig,P,T0,dur):
    """depth and error of the box at a fixed ephemeris, plus each event"""
    n=len(res); t=t0+np.arange(n)*dt; g=sig>0; ph=(t-T0+P/2)%P-P/2; cyc=np.floor((t-T0)/P+0.5); a=g&(np.abs(ph)<=dur/2)
    if not a.any(): return None
    w=np.where(g,1/np.maximum(sig,1e-9)**2,0); N=(res*w)[a].sum(); D=w[a].sum(); ev=[(int(k),float(-(res*w)[a&(cyc==k)].sum()/w[a&(cyc==k)].sum()),float(1/np.sqrt(w[a&(cyc==k)].sum())),int((a&(cyc==k)).sum())) for k in np.unique(cyc[a])]
    return -N/D,1/np.sqrt(D),ev

# ---------------- full check of one signal ----------------
IR='https://irsa.ipac.caltech.edu/TAP/sync'
def ipac(t):
    import pandas as pd
    L=t.split('\n'); h=[i for i,x in enumerate(L) if x.startswith('|')]
    if not h: return pd.DataFrame()
    e=[i for i,ch in enumerate(L[h[0]]) if ch=='|']; nm=[L[h[0]][a+1:b].strip() for a,b in zip(e[:-1],e[1:])]
    return pd.DataFrame([[x[a:b+1].strip() for a,b in zip(e[:-1],e[1:])] for x in L[h[-1]+1:] if x.strip()],columns=nm)
def gaia_cone(ra,dec,r=70.,yr0=2016.0):
    """Gaia DR3 stars around a position, with an estimated TESS magnitude (VizieR mirror first, then ESA, then IRSA)"""
    import urllib.parse, pandas as pd
    f=f'{CUT}gaia_{ra:.4f}_{dec:.4f}.csv'
    if not os.path.exists(f):
        d=None; cols=['source_id','ra','dec','pmra','pmdec','parallax','parallax_error','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','ruwe']
        try:
            b=getr(f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=gaia_dr3_source&spatial=cone&radius={r:.0f}&radunits=arcsec&objstr={ra:.6f}+{dec:+.6f}&outfmt=1&selcols={','.join(cols)}".replace('++','+%2B').replace('+-','+-'),n=2,t=30)
            if b:
                x=ipac(b.decode())
                if 'source_id' in x and 'phot_g_mean_mag' in x and len(x): d=x[cols].copy(); d['source_id']=d.source_id.str.strip(); d.iloc[:,1:]=d.iloc[:,1:].apply(pd.to_numeric,errors='coerce'); d.to_csv(f,index=False)
        except Exception: d=None
        if d is None:
            try:
                b=getr('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'I/355/gaiadr3','-c':f'{ra:.6f} {dec:+.6f}','-c.rs':f'{r:.0f}','-out.max':'9000','-out':'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,Gmag,BPmag,RPmag,RUWE'}),n=2,t=60)
                if b:
                    L=[x for x in b.decode().split('\n') if x and x[0]!='#']; L=[x.split('\t') for x in L[3:]]; L=[x for x in L if len(x)==11 and x[0].strip().isdigit()]
                    if L: d=pd.DataFrame(L,columns=['source_id','ra','dec','pmra','pmdec','parallax','parallax_error','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','ruwe']); d['source_id']=d.source_id.str.strip(); d.iloc[:,1:]=d.iloc[:,1:].apply(pd.to_numeric,errors='coerce'); d.to_csv(f,index=False)
            except Exception: d=None
        if d is None:
            q=f"select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe from gaia_dr3_source where contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},{r/3600.}))=1"
            b=getr(IR+'?'+urllib.parse.urlencode({'QUERY':q,'FORMAT':'csv'}),t=120)
            if b is None: return None
            open(f,'wb').write(b)
    d=pd.read_csv(f,dtype={'source_id':str}); c=(d.phot_bp_mean_mag-d.phot_rp_mean_mag).fillna(1.2).clip(-.2,4.5); d['T']=d.phot_g_mean_mag-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473; d['T']=d['T'].fillna(d.phot_g_mean_mag-0.6)
    return d
def yr(s): return 2018.6+(s-1)*27.4/365.25 if s<1000 else 2026.05
def pm(ra,dec,pmra,pmdec,dy): return ra+np.nan_to_num(pmra)*dy/3.6e6/np.cos(np.radians(dec)), dec+np.nan_to_num(pmdec)*dy/3.6e6
def one_sector(args):
    tid,ra0,dec0,pmra,pmdec,s,cam,ccd,P,T0,dur,kmin=args[:12]; tm=args[12] if len(args)>12 else None
    try:
        ra,dec=pm(ra0,dec0,pmra,pmdec,yr(s)-2000.); c=cut(tid,ra,dec,s,cam=cam,ccd=ccd)
        if c is None: return dict(s=s,err='no cutout')
        best=None
        for rad in (1.1,1.6,2.2):
            p=photometry(c,rad)
            if p is None: continue
            rc,res,w,info=lc.clean(p['y'],p['ok'],p['dt'],kmin)
            if rc: continue
            sg=np.where(w>0,1/np.sqrt(np.maximum(w,1e-12)),0)
            # correct for light of other stars is done later (contamination factor); choose the aperture with the least noise
            dil=1.0
            if tm is not None: dil=float(np.clip(p['med']/max(10**(-0.4*(tm-20.44))*prf(c['f'].shape[1],c['xy'][0],c['xy'][1])[p['ap']].sum(),1e-9),0.8,500.))
            if best is None or info[0]*dil<best[0]: best=(float(info[0])*dil,rad,p,res*dil,sg*dil,info)
        if best is None: return dict(s=s,err='no light curve')
        nz,rad,p,res,sg,info=best; b=boxsnr(p['t0'],p['dt'],res,sg,P,T0,dur); d=diffimage(c,P,T0,dur); out=dict(s=s,cam=cam,ccd=ccd,noise=nz,rad=rad,dt=p['dt'],t0=float(p['t0']),box=None if b is None else (float(b[0]),float(b[1])),ev=[] if b is None else b[2],med=float(p['med']),bg=float(np.nanmedian(p['bg'])))
        np.savez_compressed(f'{CUT}lc_{tid}_{s}.npz',t0=p['t0'],dt=p['dt'],res=res,sig=sg,y=p['y'],ok=p['ok'])
        if d is not None:
            D,E,ntr,n=d; w=WCS(fits.Header.fromstring(c['wh'])); x,y=c['xy']; o=w.all_pix2world([[x,y],[x+1,y],[x,y+1]],0); cd=np.cos(np.radians(dec)); J=np.array([[(o[1,0]-o[0,0])*cd,(o[2,0]-o[0,0])*cd],[o[1,1]-o[0,1],o[2,1]-o[0,1]]])*3600
            L=locate(D,E,c['xy']); out.update(D=D.astype('f4'),E=E.astype('f4'),xy=c['xy'],J=J,loc=L,ntr=ntr,med_im=p['medim'].astype('f4'),wh=c['wh'])
            v=J@np.array([L['dx'],L['dy']]); ev=np.sqrt((J@np.diag([L['ex']**2,L['ey']**2])@J.T).diagonal()); out['sky']=(float(v[0]),float(v[1]),float(ev[0]),float(ev[1]),float(L['amp']/max(L['eamp'],1e-9)))
        return out
    except Exception as e: return dict(s=s,err=repr(e)[:150])
def scene(c_xy,wh,med_im,G,ra,dec,yrs):
    """share of the light in the aperture that belongs to the target, from Gaia magnitudes and the star-image model"""
    w=WCS(fits.Header.fromstring(wh)); nx=med_im.shape[0]; tot=np.zeros_like(med_im); rows=[]
    for r in G.itertuples():
        a,b=pm(r.ra,r.dec,r.pmra,r.pmdec,yrs-2016.); x,y=w.all_world2pix([[a,b]],0)[0]; fl=10**(-0.4*(r.T-10)); im=fl*prf(nx,x,y); tot+=im; rows.append((r.source_id,x,y,fl,im,r.T))
    return tot,rows
def check(row,maxsec=40,workers=8,onlynew=False,have=()):
    """row: tid,ra,dec,pmra,pmdec,P,T0,dur,R,M. returns dict with every sector's own measurement"""
    ra,dec=pm(row['ra'],row['dec'],row['pmra'],row['pmdec'],21.0); ss=sectors(ra,dec)
    if onlynew: ss=[x for x in ss if x[0] not in have]
    if len(ss)>maxsec:   # all unused sectors (at most maxsec) plus the newest used ones
        nw=[x for x in ss if x[0]>86][-maxsec:]; od=[x for x in ss if x[0]<=86]; k=max(3,maxsec-len(nw)); ss=nw+od[-k:]
    kmin=max(.3,2.6*row['dur']); jobs=[(int(row['tid']),row['ra'],row['dec'],row['pmra'],row['pmdec'],s,cam,ccd,row['P'],row['T0'],row['dur'],kmin,row.get('T')) for s,cam,ccd in ss]
    with cf.ThreadPoolExecutor(workers) as ex: R=list(ex.map(one_sector,jobs))
    return R
def combine(R,sel=lambda s:True):
    b=[(r['box'][0],r['box'][1]) for r in R if r.get('box') and sel(r['s'])]
    if not b: return np.nan,np.nan,0
    d=np.array(b); w=1/d[:,1]**2; return float((d[:,0]*w).sum()/w.sum()),float(1/np.sqrt(w.sum())),len(b)
def offset(R):
    v=np.array([r['sky'] for r in R if 'sky' in r and np.isfinite(r['sky']).all() and r['sky'][4]>0.5 and r['sky'][2]<40])
    if len(v)==0: return None
    wx=1/(v[:,2]**2+2.0**2); wy=1/(v[:,3]**2+2.0**2); x=(v[:,0]*wx).sum()/wx.sum(); y=(v[:,1]*wy).sum()/wy.sum(); return x,y,1/np.sqrt(wx.sum()),1/np.sqrt(wy.sum()),len(v)
