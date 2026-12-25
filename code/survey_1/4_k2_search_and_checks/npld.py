# pixel test with motion regressors taken from EVEREST's ten neighbour stars (independent of the target's own pixels)
import sys,io,numpy as np,warnings; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,phot
from tpfvet import tmpl,pixmodel; from scipy.optimize import least_squares; from astropy.io import fits
warnings.simplefilter('ignore'); EXP=0.0204335981
def neighbours_basis(e,c):
    b=K.get(K.u_ev(e,c))
    if b is None: return None
    h=fits.open(io.BytesIO(b),memmap=False); return h[1].data['CADN'].astype('i8'),h[2].data['X1N'].astype('f8'),h[2].data['FPIX'].astype('f8')
def prepare(e,c,ra,dec):
    b=K.get(K.u_tp(e,c)); nb=neighbours_basis(e,c)
    if b is None or nb is None: return None
    d=phot.parse(b); r=phot.lightcurve(d,ra,dec,ret=True)
    if r is None: return None
    cad,X,fp=nb; m={int(q):i for i,q in enumerate(cad)}; ix=np.array([m.get(int(q),-1) for q in d['cad']]); r['X1N']=np.where((ix>=0)[:,None],X[np.maximum(ix,0)],np.nan); r['h1']=d['h1']; return r
def design(r,npc=14,nq=5,nc=2,dk=0.8,segd=18.):
    t=r['t']; g=r['good']&~r['thr']&np.isfinite(r['X1N']).all(1)&(np.abs(r['X1N']).sum(1)>0); X=r['X1N'][g]; med=np.median(X,0); e=1.4826*np.median(np.abs(np.diff(X,axis=0)),0)/1.414; use=e>0; u=np.clip((X[:,use]-med[use])/e[use],-80,80); sd=1.4826*np.median(np.abs(u),0); u=u*np.minimum(1,sd/3)   # favour pixels where motion dominates noise
    U,S_,V=np.linalg.svd(u-u.mean(0),full_matrices=False); C=[np.clip(U[:,j]/(1.4826*np.median(np.abs(U[:,j]-np.median(U[:,j])))+1e-12),-12,12) for j in range(min(npc,U.shape[1]))]; far=np.max([np.abs(c) for c in C[:3]],0)>9; Q=[C[a]*C[b] for a in range(nq) for b in range(a,nq)]+[C[a]*C[b]*C[k] for a in range(nc) for b in range(a,nc) for k in range(b,nc)]; Q=[(q-np.median(q))/(np.std(np.clip(q,-60,60))+1e-9) for q in Q]
    ok=g.copy(); i=np.where(g)[0]; ok[i[far]]=False; C=[c[~far] for c in C]; Q=[np.clip(q[~far],-12,12) for q in Q]; t0=t[ok].min(); L=t[ok].max()-t0+1e-3; T=t[ok]-t0; S=phot.bspl(T,max(4,int(np.ceil(L/dk))),L); ns=max(1,int(round(L/segd))); H=phot.bspl(T,ns,L) if ns>1 else np.ones((len(T),1))
    return ok,S,np.concatenate([H*c[:,None] for c in C[:8]]+[c[:,None] for c in C[8:]]+[q[:,None] for q in Q],1)
def solve(S,X,Y,m,lam):
    M=np.concatenate([S,X],1); reg=np.r_[np.full(S.shape[1],1e-5),np.full(X.shape[1],lam)]*m.sum(); A=M[m]; return M@np.linalg.solve(A.T@A+np.diag(reg),A.T@Y[m])
def test(r,eph,neigh=(),lams=(1e-5,1e-4,1e-3,1e-2,1e-1)):
    ok,S,X=design(r); t=r['t'][ok]; P,T0,du=eph[0]; q=tmpl((t-T0+P/2)%P-P/2,du); msk=q>0; oth=np.zeros(len(t),bool)
    for a,b,c in eph[1:]: oth|=np.abs((t-b+a/2)%a-a/2)<0.6*c+0.6*EXP
    F=r['F'][ok].reshape(ok.sum(),-1); im=r['im']; ny,nx=im.shape; val=np.isfinite(im).ravel(); F=np.where(np.isfinite(F),F,np.nanmedian(F,0)); F[:,~val]=0; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); core=((rr<3.2)&np.isfinite(im)&(r['s']>0)).ravel(); y=F[:,core].sum(1)[:,None]; fl=np.nansum(im.ravel()[core]); good=~(msk|oth); fit=good.copy()
    # ridge strength by cross-validation in 2-day blocks, on the summed light
    blk=((t-t[0])/2.0).astype(int)%5; best=None
    for lam in lams:
        e=np.zeros(len(t))
        for k in range(5): m=fit&(blk!=k); p=solve(S,X,y,m,lam); e[blk==k]=(y-p)[blk==k,0]
        s=1.4826*np.median(np.abs(e[fit]-np.median(e[fit]))); best=(s,lam) if best is None or s<best[0] else best
    lam=best[1]
    for it in range(5):
        z=(y-solve(S,X,y,fit,lam))[:,0]; s=1.4826*np.median(np.abs(z[fit]-np.median(z[fit]))); n=good&(np.abs(z)<4*s)
        if (n==fit).all(): break
        fit=n
    keep=(fit|(msk&(z>-0.06*fl)&(z<5*s)))&~oth; A=[F,y]; core2=((rr<2.2)&np.isfinite(im)).ravel(); w0=np.clip(F[:,core2],0,None); ft=w0.sum(1); cx=(w0*xx.ravel()[core2]).sum(1)/ft; cy=(w0*yy.ravel()[core2]).sum(1)/ft; Y=np.c_[F,y,cx,cy]; R=Y-solve(S,X,Y,fit,lam); sg=1.4826*np.median(np.abs(R[fit]-np.median(R[fit],0)),0); R=np.clip(R,-7*sg,7*sg)
    def mf(ph0): q2=tmpl((t-T0-ph0*P+P/2)%P-P/2,du); w=keep&(q2>0) if ph0==0 else fit&(q2>0); return -(q2[w,None]*R[w]).sum(0)/(q2[w]**2).sum() if w.sum()>2 else None
    D=mf(0.); null=np.array([v for v in (mf(p) for p in np.linspace(.05,.95,80)) if v is not None]); E=1.4826*np.median(np.abs(null-np.median(null,0)),0); E=np.maximum(E,sg/np.sqrt((q[keep]**2).sum())*0.9); npx=F.shape[1]; DI=D[:npx].reshape(ny,nx); EI=np.where(E[:npx]>0,E[:npx],np.inf).reshape(ny,nx); dep,edep=D[npx]/fl,E[npx]/fl
    b=np.isfinite(im)&(rr<2.3); st=least_squares(lambda p:((pixmodel(p,yy,xx)-im)[b]/np.sqrt(np.abs(im[b])+0.02*np.nanmax(im[b])+1)),[np.nansum(im[b]),r['cx'],r['cy'],0.6],bounds=([0,r['cx']-1.5,r['cy']-1.5,0.3],[np.inf,r['cx']+1.5,r['cy']+1.5,1.6])).x
    a=np.isfinite(im)&(rr<3.6)&np.isfinite(EI); g=lambda p:((pixmodel([p[0],p[1],p[2],st[3]],yy,xx)-DI)[a]/EI[a]); bs=None
    for dx in(-1.,0,1.):
        for dy in(-1.,0,1.):
            k=least_squares(g,[max(np.nansum(DI[a]),1e-3),st[1]+dx,st[2]+dy],x_scale=[max(np.nanmax(np.abs(DI[a])),1e-3),.3,.3]); bs=k if bs is None or k.cost<bs.cost else bs
    e=np.sqrt(np.diag(np.linalg.pinv(bs.jac.T@bs.jac)))
    def at(x0,y0): m=pixmodel([1,x0,y0,st[3]],yy,xx)[a]; w=1/EI[a]**2; A_=(m*DI[a]*w).sum()/(m*m*w).sum(); return (((DI[a]-A_*m)**2)*w).sum(),A_*np.sqrt((m*m*w).sum())
    c0,s0=at(st[1],st[2]); im0=np.where(core2.reshape(ny,nx),np.nan_to_num(im),0); lc=((im0*xx).sum()/im0.sum(),(im0*yy).sum()/im0.sum())
    # centroid: mf returns -(shift); a source at distance r from the light centre moves it by -depth*r
    src=[(D[npx+1+k]/dep*3.98,abs(E[npx+1+k]/dep)*3.98) for k in(0,1)]; out=dict(lam=lam,noise=s/fl,depth=dep,edepth=edep,snr=dep/edep,D=DI,E=EI,im=im,star=st,snr_star=s0,chi_star=c0,chi_free=2*bs.cost,chi_null=((DI[a]/EI[a])**2).sum(),npx=int(a.sum()),dx=(bs.x[1]-st[1])*3.98,dy=(bs.x[2]-st[2])*3.98,edx=e[1]*3.98,edy=e[2]*3.98,src=src,lc_minus_star=((lc[0]-st[1])*3.98,(lc[1]-st[2])*3.98),neigh=[],t=t,z=R[:,npx]/fl,keep=keep,fit=fit); ox,oy=st[1]-r['px'],st[2]-r['py']; out['wcs_off']=(ox*3.98,oy*3.98)
    for n in neigh: px,py=phot.sky2pix(r['h1'],n[0],n[1]); c,s1=at(px+ox,py+oy); out['neigh'].append((n[2],(px+ox-st[1])*3.98,(py+oy-st[2])*3.98,c,s1))
    return out
def text(v): return f"own depth {v['depth']*1e6:.0f}+-{v['edepth']*1e6:.0f} ppm (S/N {v['snr']:.1f}, noise {v['noise']*1e6:.0f}, ridge {v['lam']:g}) | image: S/N at star {v['snr_star']:.1f}, offset {v['dx']:+.2f}+-{v['edx']:.2f}, {v['dy']:+.2f}+-{v['edy']:.2f} arcsec, chi2 star {v['chi_star']:.0f} free {v['chi_free']:.0f} null {v['chi_null']:.0f} ({v['npx']} px) | centroid: source {v['src'][0][0]:+.1f}+-{v['src'][0][1]:.1f}, {v['src'][1][0]:+.1f}+-{v['src'][1][1]:.1f} arcsec"
