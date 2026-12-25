# pixel-level decorrelation as a Gaussian process: star = slow Matern term, pointing = polynomial kernels of the pixel fractions whose weights drift slowly in time
import sys,numpy as np,warnings; sys.path.insert(0,'/home/claude/marion/k2/code'); import phot,k2lc as K
from scipy.linalg import cho_factor,cho_solve; from scipy.optimize import minimize; from tpfvet import tmpl; warnings.simplefilter('ignore'); EXP=0.0204335981
def feats(F):
    """fractions inside the region -> whitened principal components (motion), noise-dominated ones shrunk"""
    p=F/F.sum(1)[:,None]; p=p-np.median(p,0); nz=1.4826*np.median(np.abs(np.diff(p,axis=0)),0)/1.414+1e-12; u=p/np.sqrt(nz**2+(0.02*np.median(nz))**2); s=1.4826*np.median(np.abs(u),0); u=np.clip(u,-40*np.maximum(s,1),40*np.maximum(s,1)); U,S,V=np.linalg.svd(u,full_matrices=False); k=min(10,U.shape[1]-1 if U.shape[1]>1 else 1); Z=U[:,:k]*S[:k]; sc=1.4826*np.median(np.abs(Z[:,0]))+1e-9; return np.clip(Z/sc,-6,6)
class GP:
    def __init__(s,t,F,mask,var0=None):
        """F: cadence x pixel (background subtracted) of one region; mask: True where the light curve may train the model"""
        s.t=t; s.y0=F.sum(1); s.med=np.median(s.y0); s.y=s.y0/s.med-1; s.Z=feats(F); s.train=mask&(np.abs(s.y)<0.5); s.dt2=np.abs(t[:,None]-t[None,:]); s.G=(s.Z@s.Z.T)/s.Z.shape[1]
        d=np.diff(s.y); s.w0=1.4826*np.median(np.abs(d))/1.414
    def kern(s,h,a,b):
        la,lt,l1,l2,l3,lT=h; D=np.abs(s.dt2[np.ix_(a,b)]); r=np.sqrt(3)*D/np.exp(lt); G=s.G[np.ix_(a,b)]; m=np.exp(-0.5*(D/np.exp(lT))**2); return np.exp(2*la)*(1+r)*np.exp(-r)+m*(np.exp(2*l1)*G+np.exp(2*l2)*G*G+np.exp(2*l3)*G*G*G)+1e-2
    def nll(s,x,i):
        K_=s.kern(x[:6],i,i); K_[np.diag_indices(len(i))]+=np.exp(2*x[6])+1e-10; 
        try: c=cho_factor(K_,lower=True,check_finite=False,overwrite_a=True)
        except Exception: return 1e25
        a=cho_solve(c,s.y[i],check_finite=False); return 0.5*s.y[i]@a+np.log(np.diag(c[0])).sum()+0.5*((x[1]-np.log(3))/1.0)**2+0.5*((x[5]-np.log(12))/0.8)**2
    def tune(s,nsub=900,x0=None,maxfev=140):
        i=np.where(s.train)[0]; k=max(1,len(i)//nsub); 
        i=np.concatenate([i[j:j+24] for j in range(0,len(i),24*k)]) if k>1 else i   # keep whole half-day blocks so short scales are seen
        w=np.log(max(s.w0*0.6,1e-5)); st=np.std(s.y[i])+1e-6; x=np.array([np.log(st*0.6),np.log(3.),np.log(st*.5),np.log(st*.3),np.log(st*.1),np.log(12.),w]) if x0 is None else x0
        for q in range(2):
            o=minimize(s.nll,x,args=(i,),method='Nelder-Mead',options=dict(maxfev=maxfev,initial_simplex=np.vstack([x]+[x+np.eye(7)[j]*(0.8 if j!=1 else .6) for j in range(7)]),xatol=.05,fatol=.5)); x=o.x
            # reject outliers with the current model, once
            r=s.resid(x,i,i); sg=1.4826*np.median(np.abs(r-np.median(r))); i=i[np.abs(r)<5*sg]
        s.x=x; return x
    def resid(s,x,tr,te,clipit=0):
        K_=s.kern(x[:6],tr,tr); K_[np.diag_indices(len(tr))]+=np.exp(2*x[6])+1e-10; c=cho_factor(K_,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,s.y[tr],check_finite=False); return s.y[te]-s.kern(x[:6],te,tr)@a
    def detrend(s,x=None):
        """residual of every cadence; training cadences are predicted leave-one-out so that nothing is over-fitted away"""
        x=s.x if x is None else x; tr=np.where(s.train)[0]
        for it in range(3):
            K_=s.kern(x[:6],tr,tr); K_[np.diag_indices(len(tr))]+=np.exp(2*x[6])+1e-10; c=cho_factor(K_,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,s.y[tr],check_finite=False); Ki=cho_solve(c,np.eye(len(tr)),check_finite=False) if it==2 else None
            r=np.exp(2*x[6])*a; sg=1.4826*np.median(np.abs(r-np.median(r))); 
            if it<2: tr=tr[np.abs(r)<4.5*sg]
        out=np.full(len(s.t),np.nan); out[tr]=a/np.diag(Ki); te=np.setdiff1d(np.arange(len(s.t)),tr); out[te]=s.y[te]-s.kern(x[:6],te,tr)@a; s.used=np.zeros(len(s.t),bool); s.used[tr]=True; return out
