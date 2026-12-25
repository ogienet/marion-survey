# local-regression difference imaging: predict every pixel at every cadence from out-of-transit cadences that are close in time AND in pointing
import sys,numpy as np,warnings; sys.path.insert(0,'/home/claude/marion/k2/code'); import phot,k2lc as K
from tpfvet import tmpl,pixmodel; from scipy.optimize import least_squares
warnings.simplefilter('ignore'); EXP=0.0204335981
def residuals(d,ra,dec,eph,K_=45,st=0.9,sx=0.055,only=None):
    r=phot.lightcurve(d,ra,dec,ret=True)
    if r is None: return None
    t=r['t']; x,y=r['x'],r['y']; g=r['good']&np.isfinite(x)&np.isfinite(y); ok=g&~r['thr']&(np.abs(x-np.nanmedian(x[g]))<3)&(np.abs(y-np.nanmedian(y[g]))<3); F=r['F'].reshape(len(t),-1); val=np.isfinite(r['im']).ravel(); idx=np.where(ok)[0]; T=t[idx];X=x[idx];Y=y[idx];D=F[idx]; D=np.where(np.isfinite(D),D,np.nanmedian(D,0)); D[:,~val]=0
    msk=np.zeros(len(T),bool)
    for P,T0,du in eph: ph=(T-T0+P/2)%P-P/2; msk|=np.abs(ph)<0.55*du+0.55*EXP
    tot=D[:,(r['s']>0).ravel()].sum(1); m0=np.median(tot); dv=tot/np.interp(T,T[::1],np.convolve(np.r_[[tot[0]]*12,tot,[tot[-1]]*12],np.ones(25)/25,'valid')); bad=np.abs(dv-1)>8*1.4826*np.median(np.abs(dv-np.median(dv))); tr=np.where(~msk&~bad)[0]
    R=np.full(D.shape,np.nan); W=int(2.6/EXP); pos=np.searchsorted(tr,np.arange(len(T))); want=range(len(T)) if only is None else only
    for i in want:
        c=tr[max(0,pos[i]-W):pos[i]+W]; c=c[c!=i]
        if len(c)<20: continue
        q=((T[c]-T[i])/st)**2+((X[c]-X[i])/sx)**2+((Y[c]-Y[i])/sx)**2; 
        if len(c)>K_: k=np.argpartition(q,K_)[:K_]; c=c[k]; q=q[k]
        h=q.max(); w=(1-(q/h)**1.5)**2+1e-3; A=np.c_[np.ones(len(c)),T[c]-T[i],(X[c]-X[i])/sx,(Y[c]-Y[i])/sx]; AW=A*w[:,None]; N=AW.T@A+np.diag([0,1e-2,1e-2,1e-2])*w.sum(); s=np.linalg.solve(N,AW.T@D[c]); R[i]=D[i]-s[0]
    return dict(r=r,t=T,R=R,D=D,val=val,ny=r['im'].shape[0],nx=r['im'].shape[1],idx=idx)
def analyse(o,eph,neigh=(),hdr=None):
    r=o['r']; T=o['t']; R=o['R']; P,T0,du=eph[0]; ny,nx=o['ny'],o['nx']; im=r['im']; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); f=np.isfinite(R[:,o['val'].argmax()]); msk=np.zeros(len(T),bool)
    for a,b,c in eph[1:]: msk|=np.abs((T-b+a/2)%a-a/2)<0.55*c+0.55*EXP
    f&=~msk
    def mf(y,ph0=0.):
        q=tmpl((T-T0-ph0*P+P/2)%P-P/2,du); w=f&(q>0); return -(q[w,None]*y[w]).sum(0)/(q[w]**2).sum() if w.sum()>2 else None
    s=1.4826*np.nanmedian(np.abs(R[f]),0); Z=np.clip(R,-6*s,6*s); Z=np.where(np.isfinite(Z),Z,0); D=mf(Z); null=[mf(Z,p) for p in np.linspace(.06,.94,60)]; null=np.array([v for v in null if v is not None]); E=1.4826*np.median(np.abs(null-np.median(null,0)),0); D=D-np.median(null,0)*0; D=D.reshape(ny,nx);E=np.where(E>0,E,np.inf).reshape(ny,nx); V=o['val'].reshape(ny,nx)
    # covariance-free image fit
    b=np.isfinite(im)&(rr<2.3); st=least_squares(lambda p:((pixmodel(p,yy,xx)-im)[b]/np.sqrt(np.abs(im[b])+0.02*np.nanmax(im[b])+1)),[np.nansum(im[b]),r['cx'],r['cy'],0.6],bounds=([0,r['cx']-1.5,r['cy']-1.5,0.3],[np.inf,r['cx']+1.5,r['cy']+1.5,1.6])).x
    a=V&(rr<3.6)&np.isfinite(E); g=lambda p:((pixmodel([p[0],p[1],p[2],st[3]],yy,xx)-D)[a]/E[a]); best=None
    for dx in(-1.,0,1.):
        for dy in(-1.,0,1.):
            q=least_squares(g,[max(np.nansum(D[a]),1e-3),st[1]+dx,st[2]+dy],x_scale=[max(np.nanmax(np.abs(D[a])),1e-3),.3,.3]); best=q if best is None or q.cost<best.cost else best
    cov=np.linalg.pinv(best.jac.T@best.jac); e=np.sqrt(np.diag(cov))
    def at(x0,y0): m=pixmodel([1,x0,y0,st[3]],yy,xx)[a]; w=1/E[a]**2; A=(m*D[a]*w).sum()/(m*m*w).sum(); return (((D[a]-A*m)**2)*w).sum(),A*np.sqrt((m*m*w).sum())
    c0,s0=at(st[1],st[2]); out=dict(D=D,E=E,im=im,star=st,chi_star=c0,snr_star=s0,chi_free=2*best.cost,chi_null=((D[a]/E[a])**2).sum(),npx=int(a.sum()),dx=(best.x[1]-st[1])*3.98,dy=(best.x[2]-st[2])*3.98,edx=e[1]*3.98,edy=e[2]*3.98,amp=best.x[0],neigh=[],cx=r['cx'],cy=r['cy'])
    # apertures: summed difference flux
    o_=np.argsort(-np.where(np.isfinite(im),r['s'],0).ravel()); ap={}
    for n in(2,4,7,12):
        i=o_[:n]; y=Z[:,i].sum(1)[:,None]; d=mf(y)[0]; nl=np.array([v[0] for v in (mf(y,p) for p in np.linspace(.06,.94,60)) if v is not None]); fl=np.nansum(im.ravel()[i]); ap[n]=(d/fl,1.4826*np.median(np.abs(nl-np.median(nl)))/fl)
    out['ap']=ap; ox,oy=st[1]-r['px'],st[2]-r['py']; out['wcs_off']=(ox,oy)
    for n in neigh: px,py=phot.sky2pix(hdr,n[0],n[1]); c,s1=at(px+ox,py+oy); out['neigh'].append((n[2],(px+ox-st[1])*3.98,(py+oy-st[2])*3.98,c,s1))
    return out
def text(v): return f"S/N at star {v['snr_star']:.1f}; offset x {v['dx']:+.2f}+-{v['edx']:.2f} y {v['dy']:+.2f}+-{v['edy']:.2f} arcsec; chi2 star {v['chi_star']:.1f} free {v['chi_free']:.1f} null {v['chi_null']:.1f} ({v['npx']} px); depth ppm by pixels "+' '.join(f'{n}px {a*1e6:.0f}+-{b*1e6:.0f}' for n,(a,b) in v['ap'].items())
