# own photometry from K2 target pixel files: noise-optimal pixel weights, then decorrelation against the noise-free pipeline motion
import sys,io,gzip,numpy as np; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K
SZ={'D':8,'E':4,'J':4,'K':8,'I':2,'B':1,'L':1}; TY={'D':'>f8','E':'>f4','J':'>i4','K':'>i8','I':'>i2','B':'u1','L':'u1'}
def parse(b):
    """fast reader: returns dict of arrays and headers"""
    if b[:2]==b'\x1f\x8b': b=gzip.decompress(b)
    h0,p=K.hdr(b,0); h1,p=K.hdr(b,p); nr=int(h1['NAXIS1']); n=int(h1['NAXIS2']); nf=int(h1['TFIELDS']); off=0; nm=[];fm=[];of=[]; dim=None
    for i in range(1,nf+1):
        f=h1[f'TFORM{i}']; rep=int(f[:-1] or 1); c=f[-1]; t=h1[f'TTYPE{i}']
        if t in('TIME','CADENCENO','QUALITY','POS_CORR1','POS_CORR2'): nm.append(t);fm.append(TY[c]);of.append(off)
        if t in('FLUX','FLUX_ERR','FLUX_BKG'): nm.append(t);fm.append((TY[c],(rep,)));of.append(off); dim=h1.get(f'TDIM{i}',dim)
        off+=rep*SZ[c]
    a=np.frombuffer(b,dtype=np.dtype({'names':nm,'formats':fm,'offsets':of,'itemsize':nr}),count=n,offset=p); nx,ny=[int(q) for q in dim.strip('()').split(',')]
    p2=p+nr*n; p2+=(-(p2))%2880; h2,p3=K.hdr(b,p2); ap=np.frombuffer(b,dtype='>i4',count=nx*ny,offset=p3).reshape(ny,nx)
    return dict(t=a['TIME'].astype('f8'),cad=a['CADENCENO'].astype('i8'),q=a['QUALITY'].astype('i8'),f=a['FLUX'].astype('f4').reshape(n,ny,nx),e=a['FLUX_ERR'].astype('f4').reshape(n,ny,nx),bk=a['FLUX_BKG'].astype('f4').reshape(n,ny,nx),x=a['POS_CORR1'].astype('f8'),y=a['POS_CORR2'].astype('f8'),ap=ap,h0=h0,h1=h1,nx=nx,ny=ny)
def sky2pix(h,ra,dec):
    """WCS of the FLUX column (TAN) -> 0-based pixel x,y"""
    k='4'; r0,d0=np.radians(float(h['1CRVL4'])),np.radians(float(h['2CRVL4'])); ra,dec=np.radians(ra),np.radians(dec); c=np.sin(d0)*np.sin(dec)+np.cos(d0)*np.cos(dec)*np.cos(ra-r0)
    xi=np.degrees(np.cos(dec)*np.sin(ra-r0)/c); et=np.degrees((np.cos(d0)*np.sin(dec)-np.sin(d0)*np.cos(dec)*np.cos(ra-r0))/c)
    c1,c2=float(h['1CDLT4']),float(h['2CDLT4']); A=np.array([[c1*float(h['11PC4']),c1*float(h['12PC4'])],[c2*float(h['21PC4']),c2*float(h['22PC4'])]]); u=np.linalg.solve(A,np.array([xi,et])); return u[0]+float(h['1CRPX4'])-1,u[1]+float(h['2CRPX4'])-1
BADQ=(1|2|4|8|16|32|64|256|2048|(1<<15)|(1<<16))
def lightcurve(d,ra,dec,ret=False):
    f=d['f'].astype('f8'); n,ny,nx=f.shape; good=np.isfinite(d['t'])&(d['t']>0)&((d['q']&BADQ)==0)&(np.isfinite(f).reshape(n,-1).sum(1)>5); thr=(d['q']&(1<<20))!=0
    if good.sum()<300: return None
    im=np.nanmedian(f[good&~thr],0); val=np.isfinite(im); px,py=sky2pix(d['h1'],ra,dec); yy,xx=np.mgrid[0:ny,0:nx]
    # peak nearest to the expected position (within 1.6 px)
    r=np.hypot(xx-px,yy-py); c=np.where((r<1.7)&val,im,-np.inf)
    if not np.isfinite(c).any(): return None
    j=np.unravel_index(np.argmax(c),c.shape); m=(np.hypot(xx-j[1],yy-j[0])<1.5)&val; w=np.where(m,np.clip(np.nan_to_num(im),0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
    # background from the faintest pixels
    v=im[val]; far=val&(np.hypot(xx-cx,yy-cy)>2.5); bgpix=val&(im<=np.quantile(v,0.45))
    if bgpix.sum()>=12: b=np.nanmedian(f[:,bgpix],1); f=f-b[:,None,None]; im=im-np.nanmedian(b[good])
    # stellar image: what is within ~3 px; pixels that brighten away from the star belong to neighbours
    rr=np.hypot(xx-cx,yy-cy); s=np.clip(im,0,None).copy(); s[~val|(rr>3.6)]=0
    for y in range(ny):
        for x in range(nx):
            if s[y,x]>0 and rr[y,x]>1.2:
                sx=int(np.sign(round((cx-x)/max(rr[y,x],1e-6)))); sy=int(np.sign(round((cy-y)/max(rr[y,x],1e-6)))); q=im[min(max(y+sy,0),ny-1),min(max(x+sx,0),nx-1)]
                if np.isfinite(q) and im[y,x]>1.15*q: s[y,x]=0
    e=np.nanmedian(d['e'][good],0).astype('f8'); var=np.where(np.isfinite(e)&(e>0),e**2,np.inf); snr=s/np.sqrt(var); out={}
    # candidate apertures: optimal weights, plus hard masks of the best N pixels
    o=np.argsort(-snr.ravel()); o=o[snr.ravel()[o]>0]; F=f.reshape(n,-1)
    cum=np.array([s.ravel()[o[:k]].sum()/np.sqrt(var.ravel()[o[:k]].sum()) for k in range(1,min(len(o),30)+1)]); k0=int(np.argmax(cum))+1
    ap={'opt':None,'best':o[:k0],'big':o[:min(len(o),max(k0+4,int(1.6*k0)))]}; W=np.where(np.isfinite(var),s/var,0).ravel(); W=np.where(snr.ravel()>0.12*snr.max(),W,0)
    for a,i in ap.items():
        g=np.where(np.isfinite(F),F,0)
        if a=='opt': y=(g*W).sum(1); y0=(np.where(np.isfinite(im),im,0).ravel()*W).sum(); ps=np.sqrt((W**2*np.where(np.isfinite(var),var,0).ravel()).sum())/y0
        else: y=g[:,i].sum(1); y0=np.where(np.isfinite(im),im,0).ravel()[i].sum(); ps=np.sqrt(var.ravel()[i].sum())/y0
        out[a]=(y/y0-1,ps)
    r=dict(cad=d['cad'],t=d['t'],good=good,thr=thr,x=d['x'],y=d['y'],lc=out,cx=cx,cy=cy,px=px,py=py,npix=k0)
    if ret: r.update(im=im,s=s,F=f)
    return r
def bspl(x,nk,L):
    h=L/nk; u=np.clip(x/h,0,nk-1e-6); k=u.astype(int); t=u-k; B=np.zeros((len(x),nk+3)); c=[(1-t)**3/6,(3*t**3-6*t**2+4)/6,(-3*t**3+3*t**2+3*t+1)/6,t**3/6]; i=np.arange(len(x))
    for a in range(4): B[i,k+a]=c[a]
    return B
def decor(r,y,dk=0.9,segd=12.0,order=3,nit=5):
    """joint fit of a slow spline (star) and polynomials of the pipeline motion in time segments; returns corrected flux, mask"""
    t=r['t']; x,z=r['x'],r['y']; g0=r['good']&~r['thr']&np.isfinite(x)&np.isfinite(z)&np.isfinite(y); ok=g0&(np.abs(x-np.nanmedian(x[g0]))<3)&(np.abs(z-np.nanmedian(z[g0]))<3) if g0.sum()>50 else g0
    if ok.sum()<300: ok=r['good']&~r['thr']&np.isfinite(y); x=np.zeros_like(y); z=x
    t0=np.nanmin(t[ok]); L=np.nanmax(t[ok])-t0+1e-3; T=t[ok]-t0; Y=y[ok]; X=x[ok]-np.median(x[ok]); Z=z[ok]-np.median(z[ok]); rs=lambda v:max(1.4826*np.median(np.abs(v-np.median(v))),0.02); X=np.clip(X/rs(X)/2,-4,4);Z=np.clip(Z/rs(Z)/2,-4,4)
    S=bspl(T,max(4,int(np.ceil(L/dk))),L); ns=max(1,int(round(L/segd))); H=bspl(T,max(1,ns-1),L) if ns>2 else np.ones((len(T),1)); P=[X**a*Z**b for a in range(order+1) for b in range(order+1-a) if a+b>0]
    M=np.concatenate([S]+[H*p[:,None] for p in P],1); reg=np.concatenate([np.full(S.shape[1],1e-4),np.full(M.shape[1]-S.shape[1],1e-2)]); m=np.ones(len(Y),bool)
    for it in range(nit):
        A=M[m]; c=np.linalg.solve(A.T@A+np.diag(reg*m.sum()/M.shape[1]),A.T@Y[m]); res=Y-M@c; s=1.4826*np.median(np.abs(res[m]-np.median(res[m]))); m2=np.abs(res)<3.5*s
        if (m2==m).all(): break
        m=m2
    mot=M[:,S.shape[1]:]@c[S.shape[1]:]; yc=np.full(len(y),np.nan); yc[ok]=Y-mot; return yc,s
