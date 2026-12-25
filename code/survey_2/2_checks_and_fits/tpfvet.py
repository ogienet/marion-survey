# pixel-level test of a K2 candidate: where on the detector does the dimming come from?
import sys,numpy as np,warnings; sys.path.insert(0,'/home/claude/marion/k2e/code'); import k2lc as K,phot
from scipy.optimize import least_squares
from scipy.special import erf
warnings.simplefilter('ignore')
EXP=0.0204335981
def tmpl(d,T,e=EXP):
    d=np.abs(d); hi=0.5*(T+e); lo=0.5*abs(T-e); top=min(1.,T/e); return np.where(d>=hi,0,np.where(d<=lo,top,top*(hi-d)/(hi-lo)))
def design(r,dk=0.8,segd=11.,npc=7,nq=3,mask=None):
    """slow spline (star) + pixel-level decorrelation: principal components of the pixel fractions in the star's core, first and second order, allowed to change slowly"""
    t=r['t']; x,z=r['x'],r['y']; g0=r['good']&~r['thr']; h=g0&np.isfinite(x)&np.isfinite(z)
    ok=g0&(np.abs(x-np.nanmedian(x[h]))<3)&(np.abs(z-np.nanmedian(z[h]))<3) if h.sum()>300 else g0
    n,ny,nx=r['F'].shape; yy,xx=np.mgrid[0:ny,0:nx]; core=(np.hypot(xx-r['cx'],yy-r['cy'])<2.6)&np.isfinite(r['im'])&(r['s']>0); F=r['F'][ok][:,core]; F=np.where(np.isfinite(F),F,np.nanmedian(F,0)); tot=F.sum(1); ok2=tot>0.3*np.median(tot); i=np.where(ok)[0]; ok=ok.copy(); ok[i[~ok2]]=False; F=F[ok2]; p=F/F.sum(1)[:,None]; p=p-np.median(p,0); e=1.4826*np.median(np.abs(np.diff(p,axis=0)),0)/1.414+1e-9; u=np.clip(p/e,-60,60)
    U,S_,V=np.linalg.svd(u-u.mean(0),full_matrices=False); k=min(npc,U.shape[1]-1); C=[U[:,j]/U[:,j].std() for j in range(k)]; Q=[C[a]*C[b] for a in range(min(nq,k)) for b in range(a,min(nq,k))]+[C[0]**3]; X=[np.clip(c,-6,6) for c in C]+[np.clip(c-c.mean(),-15,15)/max(c.std(),1e-9) for c in Q]
    t0=np.nanmin(t[ok]); L=np.nanmax(t[ok])-t0+1e-3; T=t[ok]-t0; S=phot.bspl(T,max(4,int(np.ceil(L/dk))),L); ns=max(1,int(round(L/segd))); H=phot.bspl(T,max(1,ns-2),L) if ns>3 else np.ones((len(T),1))
    M=np.concatenate([S]+[H*c[:,None] for c in X],1); reg=np.concatenate([np.full(S.shape[1],1e-4),np.full(M.shape[1]-S.shape[1],0.03)]); return ok,M,reg,S.shape[1]
def pixmodel(p,yy,xx):
    a,x0,y0,s=p; q=np.sqrt(2)*s; return a*0.25*(erf((xx-x0+.5)/q)-erf((xx-x0-.5)/q))*(erf((yy-y0+.5)/q)-erf((yy-y0-.5)/q))
def vet(d,ra,dec,eph,neigh=()):
    """eph: list of (P,T0,dur) with T0 in BJD-2454833; the first is tested, the rest are masked. neigh: list of (ra,dec,G)"""
    r=phot.lightcurve(d,ra,dec,ret=True)
    if r is None: return None
    P,T0,du=eph[0]; ok,M,reg,ns=design(r); t=r['t'][ok]; ph=lambda P,T0:(t-T0+P/2)%P-P/2; q=tmpl(ph(P,T0),du); inn=q>0; msk=inn.copy()
    for P2,T2,d2 in eph[1:]: msk|=np.abs(ph(P2,T2))<0.6*d2+0.6*EXP
    F=r['F'][ok]; F=F.reshape(len(F),-1); n,npx=F.shape; ny,nx=r['im'].shape; use=np.isfinite(F).mean(0)>0.97; F=np.where(np.isfinite(F),F,np.nanmedian(F,0)); D=np.full(npx,np.nan);E=np.full(npx,np.nan); fit=~msk; good=np.ones(n,bool)
    tot=F[:,use].sum(1)
    for it in range(4):
        m=fit&good; A=M[m]; G=np.linalg.inv(A.T@A+np.diag(reg*m.sum()/M.shape[1])); C=G@(A.T@F[m]); R=F-M@C; z=R[:,use].sum(1); s=1.4826*np.median(np.abs(z[m]-np.median(z[m]))); g2=np.abs(z)<4.5*s; g2=g2|inn&(z>-8*s)&(z<4*s)
        if (g2==good).all(): break
        good=g2
    w=good&inn; near=good&~msk
    for p in np.where(use)[0]:
        x=R[:,p]; s=1.4826*np.median(np.abs(x[near]-np.median(x[near]))); s=max(s,1e-9); Q=(q[w]**2).sum()
        if Q<=0: continue
        D[p]=-(q[w]*np.clip(x[w],-8*s,8*s)).sum()/Q; E[p]=s/np.sqrt(Q)
    D=D.reshape(ny,nx);E=E.reshape(ny,nx); im=r['im']; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); a=np.isfinite(D)&np.isfinite(E)&(rr<4.0)
    # star model
    b=np.isfinite(im)&(rr<2.3); f=lambda p:((pixmodel(p,yy,xx)-im)[b]/np.sqrt(np.abs(im[b])+0.02*np.nanmax(im[b])+1)); st=least_squares(f,[np.nansum(im[b]),r['cx'],r['cy'],0.6],bounds=([0,r['cx']-1.5,r['cy']-1.5,0.3],[np.inf,r['cx']+1.5,r['cy']+1.5,1.6])).x
    g=lambda p:((pixmodel([p[0],p[1],p[2],st[3]],yy,xx)-D)[a]/E[a]); best=None
    for dx in(-1.,0,1.):
        for dy in(-1.,0,1.):
            o=least_squares(g,[max(np.nansum(D[a]),1e-3),st[1]+dx,st[2]+dy],x_scale=[max(np.nanmax(np.abs(D[a])),1e-3),.3,.3])
            if best is None or o.cost<best.cost: best=o
    J=best.jac; cov=np.linalg.pinv(J.T@J); amp,x1,y1=best.x; e=np.sqrt(np.diag(cov)); 
    def chi_at(x0,y0): m=pixmodel([1,x0,y0,st[3]],yy,xx)[a]; w2=1/E[a]**2; A=(m*D[a]*w2).sum()/(m*m*w2).sum(); return (((D[a]-A*m)**2)*w2).sum(),A/np.sqrt(1/(m*m*w2).sum())
    c0,s0=chi_at(st[1],st[2]); out=dict(chi_free=2*best.cost,chi_star=c0,snr_star=s0,chi_null=((D[a]/E[a])**2).sum(),npx=int(a.sum()),dx=x1-st[1],dy=y1-st[2],edx=e[1],edy=e[2],off=np.hypot(x1-st[1],y1-st[2])*3.98,eoff=np.hypot(e[1],e[2])/np.sqrt(2)*3.98,star=st,amp=amp,ntrpts=int(w.sum()),D=D,E=E,im=im,cx=r['cx'],cy=r['cy'],neigh=[])
    ox,oy=st[1]-r['px'],st[2]-r['py']
    for (a1,d1,G1) in neigh: px,py=phot.sky2pix(d['h1'],a1,d1); c,s1=chi_at(px+ox,py+oy); out['neigh'].append((G1,(px+ox-st[1])*3.98,(py+oy-st[2])*3.98,c,s1))
    # light curves in three apertures with the same decorrelation
    lcs={}
    for k,(y,ps) in r['lc'].items(): Y=y[ok]; m=fit&good; C2=G@(M[m].T@Y[m]); x=Y-M@C2; s=1.4826*np.median(np.abs(x[near]-np.median(x[near]))); Q=(q[w]**2).sum(); lcs[k]=(-(q[w]*x[w]).sum()/Q,s/np.sqrt(Q),s); out['res_'+k]=(t,x,good)
    out['ap']=lcs
    # flux-weighted centroid in the core, same decorrelation: shift in transit -> implied position of the dimming source
    core=(rr<2.1)&np.isfinite(im); FF=F.reshape(len(F),ny,nx); w0=np.clip(FF[:,core],0,None); ft=w0.sum(1); mcore=np.nansum(im[core]); cen=[]
    for co in(xx,yy):
        Y=(w0*co[core]).sum(1)/ft; m=fit&good; C2=np.linalg.solve(M[m].T@M[m]+np.diag(3*reg*m.sum()/M.shape[1]),M[m].T@Y[m]); x=Y-M@C2; s=1.4826*np.median(np.abs(x[near]-np.median(x[near]))); x=np.clip(x,-5*s,5*s); Q=(q[w]**2).sum(); a=(q[w]*x[w]).sum()/Q
        bl=[]; P_=eph[0][0]
        for f in np.linspace(0.08,0.92,40): q2=tmpl((t-T0-f*P_+P_/2)%P_-P_/2,du); w2=good&~msk&(q2>0); bl.append((q2[w2]*x[w2]).sum()/max((q2[w2]**2).sum(),1e-9)) if w2.sum()>3 else None
        cen.append((a,max(s/np.sqrt(Q),1.4826*np.median(np.abs(np.array(bl)-np.median(bl))) if len(bl)>8 else 0)))
    dep=lcs['big'][0]; out['shift']=cen; out['src']=[(-a/dep*3.98,abs(e_/dep)*3.98) for a,e_ in cen]; ycen=[(np.where(core,np.nan_to_num(im),0)*co).sum()/np.where(core,np.nan_to_num(im),0).sum() for co in(xx,yy)]; out['cen_minus_star']=[(ycen[0]-st[1])*3.98,(ycen[1]-st[2])*3.98]; return out
