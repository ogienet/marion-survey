# Gaussian process for fast rotators: slow term + quasi-periodic rotation term + (K2 only) pixel motion terms; real transits masked, errors from whole fake transits left out
import sys,os,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,gppld,phot,loc,k2lc as K,tlc
from tpfvet import tmpl; from scipy.linalg import cho_factor,cho_solve; from scipy.optimize import minimize; EXP=0.0204335981; W=V.W
class QP:
    def __init__(s,t,y,train,Z=None,prot=None):
        s.t=t; s.y=y; s.train=train; s.dt=np.abs(t[:,None]-t[None,:]); s.G=None if Z is None else Z@Z.T/Z.shape[1]; s.prot=prot; s.sinp=None if prot is None else np.sin(np.pi*s.dt/prot)**2; s.w0=1.4826*np.median(np.abs(np.diff(y)))/1.414
        a=np.std(y[train]); s.x0=np.array([np.log(a*.4),np.log(3.),np.log(a*.8),np.log(.5),np.log(12.),np.log(a*.3),np.log(a*.2),np.log(a*.08),np.log(12.),np.log(max(s.w0*.6,1e-5))])
        s.free=[0,1]+([2,3,4] if prot else [])+([5,6,7,8] if Z is not None else [])+[9]
    def kern(s,x,a,b):
        D=s.dt[np.ix_(a,b)]; r=np.sqrt(3)*D/np.exp(x[1]); k=np.exp(2*x[0])*(1+r)*np.exp(-r)+1e-2
        if s.prot: k+=np.exp(2*x[2])*np.exp(-2*s.sinp[np.ix_(a,b)]/np.exp(2*x[3])-.5*(D/np.exp(x[4]))**2)
        if s.G is not None: G=s.G[np.ix_(a,b)]; k+=np.exp(-.5*(D/np.exp(x[8]))**2)*(np.exp(2*x[5])*G+np.exp(2*x[6])*G*G+np.exp(2*x[7])*G*G*G)
        return k
    def nll(s,v,i):
        x=s.x0.copy(); x[s.free]=v; A=s.kern(x,i,i); A[np.diag_indices(len(i))]+=np.exp(2*x[9])+1e-10
        try: c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True)
        except Exception: return 1e25
        a=cho_solve(c,s.y[i],check_finite=False); return .5*s.y[i]@a+np.log(np.diag(c[0])).sum()+.5*((x[1]-np.log(3))/1.)**2+.5*((x[4]-np.log(12))/.8)**2+.5*((x[8]-np.log(12))/.8)**2+.5*((x[3]-np.log(.5))/.6)**2
    def tune(s,nsub=700,maxfev=220):
        i=np.where(s.train)[0]; k=max(1,len(i)//nsub); i=np.concatenate([i[j:j+30] for j in range(0,len(i),30*k)]) if k>1 else i; v=s.x0[s.free]
        for q in range(2):
            o=minimize(s.nll,v,args=(i,),method='Nelder-Mead',options=dict(maxfev=maxfev,initial_simplex=np.vstack([v]+[v+np.eye(len(v))[j]*.6 for j in range(len(v))]),xatol=.04,fatol=.4)); v=o.x; x=s.x0.copy(); x[s.free]=v; A=s.kern(x,i,i); A[np.diag_indices(len(i))]+=np.exp(2*x[9])+1e-10; a=cho_solve(cho_factor(A,lower=True),s.y[i]); r=np.exp(2*x[9])*a; sg=1.4826*np.median(np.abs(r-np.median(r))); i=i[(np.abs(r)<4.5*sg)]
        s.x=x; return x
    def solve(s,up=3.5,dn=5.):
        """final solution; flares (high points) are cut harder than low points"""
        x=s.x; tr=np.where(s.train)[0]
        for it in range(4):
            A=s.kern(x,tr,tr); A[np.diag_indices(len(tr))]+=np.exp(2*x[9])+1e-10; c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,s.y[tr],check_finite=False); r=np.exp(2*x[9])*a; sg=1.4826*np.median(np.abs(r-np.median(r)))
            if it<3: tr=tr[(r<up*sg)&(r>-dn*sg)]
        s.Ki=cho_solve(c,np.eye(len(tr)),check_finite=False); s.a=a; s.tr=tr; n=len(s.t); s.pos=np.full(n,-1); s.pos[tr]=np.arange(len(tr)); te=np.setdiff1d(np.arange(n),tr); s.z=np.full(n,np.nan); s.z[tr]=a/np.diag(s.Ki); s.z[te]=s.y[te]-s.kern(x,te,tr)@a; s.sig=1.4826*np.median(np.abs(s.z[tr])); s.used=np.zeros(n,bool); s.used[tr]=True; return s
    def real(s,P,T0,du,exp=EXP):
        q=tmpl((s.t-T0+P/2)%P-P/2,du,exp); g=(q>0)&np.isfinite(s.z)&(s.z<4*s.sig)&(s.z>-8*s.sig); return (q[g]*s.z[g]).sum(),(q[g]**2).sum(),q,g
    def fakes(s,P,T0,du,phs,exp=EXP):
        out=[]
        for f in phs:
            q=tmpl((s.t-T0-f*P+P/2)%P-P/2,du,exp); i=np.where((q>0)&(s.pos>=0))[0]
            if len(i)<2: out.append((0,0)); continue
            cyc=np.round((s.t[i]-T0-f*P)/P); a=b=0.
            for c in np.unique(cyc): j=i[cyc==c]; p=s.pos[j]; z=np.linalg.solve(s.Ki[np.ix_(p,p)],s.a[p]); g=(z<4*s.sig)&(z>-8*s.sig); a+=(q[j][g]*z[g]).sum(); b+=(q[j][g]**2).sum()
            out.append((a,b))
        return np.array(out)
def rot(t,y,pmin=.2,pmax=3.):
    f=np.arange(1/pmax,1/pmin,.1/(t[-1]-t[0])); c=np.array([np.abs(np.exp(2j*np.pi*q*t)@(y-y.mean())) for q in f]); return 1/f[c.argmax()]
def tess(tic,secs,P,T0,du,prot=None):
    """list of QP solutions of the TESS sectors (10 min grid)"""
    out=[]
    for s in secs:
        b=tlc.fetch(tlc.url(tic,s)); 
        if b is None: continue
        a,m=tlc.parse(b); g=tlc.togrid(a)
        if g is None: continue
        t0,dt,n,y,ok=g; t=t0+np.arange(n)*dt+2457000-2454833; t,y=t[ok],y[ok].astype('f8'); k=np.abs(y-np.median(y))<8*1.4826*np.median(np.abs(y-np.median(y))); t,y=t[k],y[k]; msk=np.abs((t-T0+P/2)%P-P/2)<0.5*du+0.012; p=prot or rot(t,y); q=QP(t,y,~msk,None,p); q.tune(); q.solve(); q.sector=s; q.dt_=dt; q.dt=None; q.sinp=None; print(f'   TESS sector {s}: {len(t)} points, noise {q.sig*1e6:.0f} ppm (raw scatter {np.std(y)*1e6:.0f}), rotation {p:.4f} d',flush=True); out.append(q)
    return out
def k2(e,c,x,ephs,prot,reg=('all','small')):
    d=phot.parse(K.get(K.u_tp(e,c))); a,dd=loc.sky(x,c); r=phot.lightcurve(d,a,dd,ret=True); o=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); g=r['good']&~r['thr']; F=r['F'][g]; T=r['t'][g]; F=np.where(np.isfinite(F),F,np.nanmedian(F,0)[None]); tot=F[:,o['core']].sum(1); k=(tot>.4*np.median(tot))&(tot<2.5*np.median(tot)); F=F[k];T=T[k]; msk=np.zeros(len(T),bool); out={}
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<0.5*du+0.5*EXP+0.002
    for nm in reg:
        m=o['mask'][nm]; y=F[:,m].sum(1); y=y/np.median(y)-1; q=QP(T,y,~msk&(np.abs(y)<.5),gppld.feats(F[:,m]),prot); q.tune(maxfev=260); q.solve(); q.dt=None; q.sinp=None; q.G=None; print(f'   K2 C{c} {nm}: noise {q.sig*1e6:.0f} ppm',flush=True); out[nm]=q
    return out
def total(L,P,T0,du,exps,n=300,seed=1,label=''):
    """joint depth of several solutions with errors from fake transits"""
    phs=np.random.default_rng(seed).uniform(.03,.97,n); A=B=0; N=np.zeros((n,2)); per=[]
    for q,ex in zip(L,exps): a,b,_,_=q.real(P,T0,du,ex); f=q.fakes(P,T0,du,phs,ex); w=1/q.sig**2; A+=w*a;B+=w*b;N+=w*f; per.append((-a/b if b>0 else np.nan,q.sig/np.sqrt(b) if b>0 else np.nan))
    g=N[:,1]>.5*B; s=-N[g,0]/np.sqrt(N[g,1]); e=np.std(s); S=-A/np.sqrt(B)/e; print(f"{label} P {P:.5f} dur {du*24:.2f} h: depth {-A/B*1e6:.0f}+-{e/np.sqrt(B)*1e6:.0f} ppm = {S:.1f} sigma (block errors, inflation {e:.2f}); strongest of {g.sum()} fake dips {s.max()/e:.1f} | "+' '.join(f'{a*1e6:.0f}+-{b*1e6:.0f}' for a,b in per),flush=True); return -A/B,e/np.sqrt(B),S
