"""blended stars: a star model (one common shape, core + wing) is fitted to the mean image at the catalogue places of the target and its neighbours; the loss image is then fitted with the target alone (free place), and with every neighbour instead"""
from place import *
from pics import nbrs,wcs
from scipy.optimize import least_squares
from scipy.signal import medfilt
def star(xx,yy,x0,y0,p):
    sx,sy,rho,fw,k=p; out=0.; s=(np.arange(3)-1)/3.
    for a in s:
        for b in s:
            dx=xx+a-x0; dy=yy+b-y0; u=((dx/sx)**2-2*rho*dx*dy/sx/sy+(dy/sy)**2)/(1-rho**2); out=out+np.exp(-u/2)*(1-fw)+fw*np.exp(-u/2/k**2)/k**2
    return out/9/(2*np.pi*sx*sy*np.sqrt(1-rho**2))
def sky_nb(e):
    """neighbours in sky offsets, from the campaign whose header gives them; checked in every campaign against the image"""
    return None
def go(i,rad=2.7,only=None):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e); REF=None
    for x in l.tt:
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['ROLL']; good=q.good.copy(); w=wcs(o)
        ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; im=o.im0; px,nb=nbrs(l.e,c,o)
        # sky places of the neighbours: the pixel offsets in the header belong to the first campaign of the star; carry them over by the sky
        if REF is None: REF=[(n[0],w.all_pix2world([[n[1],n[2]]],0)[0],n[3]) for n in nb if np.isfinite(n[3]) and n[3]<o.kp+4]
        P=[(o.p['EPIC'] if 'EPIC' in o.p else l.e,px,o.kp)]+[(a,w.all_world2pix([s],0)[0],m) for a,s,m in REF]; P=[p for p in P if -3<p[1][0]<nx+2 and -3<p[1][1]<ny+2]
        ok=o.val; sg=np.sqrt(np.clip(im,1,None)*0.04**2*np.clip(im,1,None)+(0.003*im[(np.abs(xx-px[0])<3)&(np.abs(yy-px[1])<3)].max())**2)
        def model(p,full_=False):
            sh=(np.exp(p[2]),np.exp(p[3]),np.tanh(p[4]),1/(1+np.exp(-p[5])),2.3); M=[star(xx,yy,s[1][0]+p[0],s[1][1]+p[1],sh)[ok] for s in P]+[np.ones(ok.sum())]; M=np.array(M).T/sg[ok][:,None]; co=np.linalg.lstsq(M,im[ok]/sg[ok],rcond=None)[0]
            return (co,sh) if full_ else M@co-im[ok]/sg[ok]
        best=None
        for s0 in (.6,.9):
            f=least_squares(model,[0,0,np.log(s0),np.log(s0),0,-1.5],bounds=([-1.5,-1.5,-1.2,-1.2,-1.5,-5],[1.5,1.5,1,1,1.5,2]),loss='soft_l1',max_nfev=80); best=f if best is None or f.cost<best.cost else best
        co,sh=model(best.x,True); pl=[(p[0],p[1][0]+best.x[0],p[1][1]+best.x[1],p[2],a) for p,a in zip(P,co)]; res_=(im[ok]-sum(a*star(xx,yy,X,Y,sh)[ok] for _,X,Y,_,a in pl)-co[-1]); 
        # loss image, lone bright/dark pixel points taken out first
        idx,Y,Rr,Q=pixres(o,q,good); t=q.t[good]; s1=1.4826*np.median(np.abs(Rr),0)+1e-9; med=np.median([np.vstack([Rr[:1],Rr[:-1]]),np.vstack([Rr[1:],Rr[-1:]]),np.vstack([Rr[2:],Rr[-2:]])],0); bad=np.abs(Rr-med)>7*s1; Rr=np.where(bad,med,Rr)
        tt=np.arange(t[0]+0.2,t[-1]-0.2,max(l.dur/2,0.04)); tt=tt[~near(tt,D,l.dur/2+0.05)]; N,Dn=sums(t,Rr,Q,l.dur,np.r_[x,tt]); I=-N[0]/Dn[0]; k=Dn[1:]>0.5*full(l.dur); NU=(-N[1:][k]/np.sqrt(Dn[1:][k])[:,None])/np.sqrt(Dn[0])
        _,x0,y0,_,F0=pl[0]; u=(ok&(np.hypot(xx-x0,yy-y0)<rad)).ravel(); V=NU[:,u]; C=np.cov(V.T); reg=.02; Ci=np.linalg.inv((1-reg)*C+reg*np.diag(np.diag(C))+np.eye(len(C))*reg*np.median(np.diag(C)))
        st=lambda X,Y_:star(xx,yy,X,Y_,sh).ravel(); d=.2
        Tm=np.array([st(x0,y0)[u],-(st(x0+d,y0)-st(x0-d,y0))[u]/(-2*d),-(st(x0,y0+d)-st(x0,y0-d))[u]/(-2*d)]); Hi=np.linalg.inv(Tm@Ci@Tm.T)
        fit=lambda v:(lambda a:(a[0],a[1]/a[0],a[2]/a[0]))(Hi@(Tm@Ci@v)); amp=lambda v,T:(T@Ci@v)/(T@Ci@T); a0=amp(I[u],Tm[0]); an=np.array([amp(v,Tm[0]) for v in V]); ea=np.std(np.clip(an,-5*1.4826*np.median(abs(an)),5*1.4826*np.median(abs(an)))); b=fit(I[u]); F=np.array([fit(v+max(a0,2*ea)*Tm[0]) for v in V]); e_=1.4826*np.median(np.abs(F-np.median(F,0)),0); cv=np.cov(np.clip(F[:,1:]-np.median(F[:,1:],0),-4*e_[1:],4*e_[1:]).T); chi=float(np.array(b[1:])@np.linalg.inv(cv)@np.array(b[1:])); from scipy.stats import chi2 as c2
        s=f"{i} {l.e} C{c} {x:.2f}: target model {F0:.3g} e/s (Kp {o.kp:.1f}), rms left {np.std(res_):.0f}; loss at the target {a0:.0f}+-{ea:.0f} e/s ({a0/ea:.1f}s) = {f0(a0/F0)}+-{f0(ea/F0)} ppm of the target; free place {b[1]:+.2f}+-{e_[1]:.2f}, {b[2]:+.2f}+-{e_[2]:.2f} px = {np.hypot(b[1],b[2])*3.98:.1f}\" p {c2.sf(chi,2):.3f}"
        u2=ok.ravel()&(np.min([np.hypot(xx-X,yy-Y_) for _,X,Y_,_,_ in pl],0).ravel()<2.7); V2=NU[:,u2]; C2=np.cov(V2.T); C2i=np.linalg.inv((1-.05)*C2+.05*np.diag(np.diag(C2))+np.eye(len(C2))*.05*np.median(np.diag(C2)))
        for nme,X,Y_,m,a in pl: T=st(X,Y_)[u2]; A=(T@C2i@I[u2])/(T@C2i@T); g=(T@C2i@I[u2])**2/(T@C2i@T)*np.sign(A); n=np.array([(T@C2i@v)/(T@C2i@T) for v in V2]); s+=f"\n      as if from {nme} Kp{m:.1f} at ({X-x0:+.1f},{Y_-y0:+.1f}): chi2 explained {g:.0f}, loss {A:.0f}+-{np.std(n):.0f} e/s = {A/max(a,1)*1e6:.0f} ppm of it"
        print(s,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        try: go(int(a))
        except Exception:
            import traceback; traceback.print_exc()
