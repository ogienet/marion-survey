# where does the dimming come from? centroid of the star's light, corrected with the motion of ten OTHER stars (EVEREST neighbour vectors), Gaussian process in motion and time.
# a source at distance r from the light centre that dims the total light by delta moves the centroid by -delta*r.
import sys,numpy as np,warnings; sys.path.insert(0,'/home/claude/marion/k2/code'); import phot,k2lc as K,loc,npld
from scipy.linalg import cho_factor,cho_solve; from scipy.optimize import minimize; from tpfvet import tmpl; warnings.simplefilter('ignore'); EXP=0.0204335981
def motion(X,g,npc=6):
    X=X[g]; med=np.median(X,0); e=1.4826*np.median(np.abs(np.diff(X,axis=0)),0)/1.414; use=e>0; u=np.clip((X[:,use]-med[use])/e[use],-80,80); sd=1.4826*np.median(np.abs(u),0); u=u*np.minimum(1,sd/3); U,S,V=np.linalg.svd(u-u.mean(0),full_matrices=False); C=U[:,:npc]*S[:npc]; s1=1.4826*np.median(np.abs(C[:,0]-np.median(C[:,0]))); return np.clip(C/s1,-6,6)
class G2:
    """kernel: Matern-3/2 in time + [linear + RBF in motion] * slow drift in time + white"""
    def __init__(s,t,y,M,train):
        s.t=t; s.sc=1.4826*np.median(np.abs(y-np.median(y))); s.y=(y-np.median(y))/s.sc; s.M=M; s.train=train&(np.abs(s.y)<12); s.dt=np.abs(t[:,None]-t[None,:]).astype('f4'); s.L=(M@M.T).astype('f4'); w=np.r_[1,np.minimum(1,np.std(M[:,1:],0)*0+1)]; q=M*w; n=(q*q).sum(1); s.D=np.maximum(n[:,None]+n[None,:]-2*q@q.T,0).astype('f4')
        s.w0=1.4826*np.median(np.abs(np.diff(s.y)))/1.414
    def k(s,h,a,b):
        la,lt,ll,lr,lm,lT=h; d=s.dt[np.ix_(a,b)].astype('f8'); r=np.sqrt(3)*d/np.exp(lt); m=np.exp(-0.5*(d/np.exp(lT))**2); return np.exp(2*la)*(1+r)*np.exp(-r)+m*(np.exp(2*ll)*s.L[np.ix_(a,b)]+np.exp(2*lr)*np.exp(-0.5*s.D[np.ix_(a,b)]/np.exp(2*lm)))+1.
    def nll(s,x,i):
        A=s.k(x[:6],i,i); A[np.diag_indices(len(i))]+=np.exp(2*x[6])+1e-8
        try: c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True)
        except Exception: return 1e25
        a=cho_solve(c,s.y[i],check_finite=False); return 0.5*s.y[i]@a+np.log(np.diag(c[0])).sum()+0.5*((x[1]-np.log(4))/1.)**2+0.5*((x[5]-np.log(12))/.8)**2+0.5*(x[4]/1.2)**2
    def tune(s,nsub=700,maxfev=160,x0=None):
        i=np.where(s.train)[0]; k=max(1,len(i)//nsub); i=np.concatenate([i[j:j+24] for j in range(0,len(i),24*k)]) if k>1 else i
        x=np.array([-1.5,np.log(4.),-0.3,-0.7,0.,np.log(12.),np.log(max(s.w0*.6,1e-4))]) if x0 is None else x0
        for q in range(2):
            o=minimize(s.nll,x,args=(i,),method='Nelder-Mead',options=dict(maxfev=maxfev,initial_simplex=np.vstack([x]+[x+np.eye(7)[j]*.7 for j in range(7)]),xatol=.04,fatol=.4)); x=o.x
            A=s.k(x[:6],i,i); A[np.diag_indices(len(i))]+=np.exp(2*x[6])+1e-8; a=cho_solve(cho_factor(A,lower=True),s.y[i]); r=np.exp(2*x[6])*a; sg=1.4826*np.median(np.abs(r-np.median(r))); i=i[np.abs(r)<5*sg]
        s.x=x; return x
    def detrend(s):
        x=s.x; tr=np.where(s.train)[0]
        for it in range(3):
            A=s.k(x[:6],tr,tr); A[np.diag_indices(len(tr))]+=np.exp(2*x[6])+1e-8; c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,s.y[tr],check_finite=False); r=np.exp(2*x[6])*a; sg=1.4826*np.median(np.abs(r-np.median(r)))
            if it<2: tr=tr[np.abs(r)<4.5*sg]
        Ki=cho_solve(c,np.eye(len(tr)),check_finite=False); out=np.full(len(s.t),np.nan); out[tr]=a/np.diag(Ki); te=np.setdiff1d(np.arange(len(s.t)),tr); out[te]=s.y[te]-s.k(x[:6],te,tr)@a; s.used=np.zeros(len(s.t),bool); s.used[tr]=True; return out*s.sc
def prep(e,c,x,rad=3.0):
    a,dd=loc.sky(x,c); r=npld.prepare(e,c,a,dd)
    if r is None: return None
    im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); g=r['good']&~r['thr']&np.isfinite(r['X1N']).all(1)&(np.abs(r['X1N']).sum(1)>0); F=r['F'][g].reshape(g.sum(),ny,nx); core=(rr<rad)&np.isfinite(im)&(r['s']>0); F=np.where(np.isfinite(F),F,np.nanmedian(F,0)[None]); tot=F[:,core].sum(1); M=motion(r['X1N'],g); ok=(tot>.4*np.median(tot))&(tot<2.5*np.median(tot)); return dict(t=r['t'][g][ok],F=F[ok],tot=tot[ok],M=M[ok],core=core,xx=xx,yy=yy,im=im,cx=r['cx'],cy=r['cy'],px=r['px'],py=r['py'],h1=r['h1'])
def run(o,ephs,rad=None,verbose=False):
    """centroid residuals of one campaign"""
    core=o['core'] if rad is None else o['core']&(np.hypot(o['xx']-o['cx'],o['yy']-o['cy'])<rad); F=o['F'][:,core]; tot=F.sum(1); X=(F*o['xx'][core]).sum(1)/tot; Y=(F*o['yy'][core]).sum(1)/tot; T=o['t']; msk=np.zeros(len(T),bool)
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<0.5*du+0.5*EXP+0.002
    out={}
    for nm,y in(('x',X),('y',Y)):
        g=G2(T,y,o['M'],~msk); g.tune(); z=g.detrend(); out[nm]=(z,g.used); 
        if verbose: print('   centroid',nm,'raw %.1f mpx -> %.2f mpx, point to point %.2f; hyper'%(g.sc*1e3,1.4826*np.median(np.abs(z[g.used]))*1e3,g.w0*g.sc*1e3),np.round(g.x,1),flush=True)
    out['x0'],out['y0']=np.median(X),np.median(Y); return out
def shift(T,z,used,eph):
    v=loc.measure(T,z,used,[eph]); return (np.nan,np.nan) if v is None else (-v[0],v[1])
