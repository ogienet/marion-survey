# transit fit of one candidate: batman model (29.4 min exposures), stellar density prior from the Mann relations, ensemble MCMC in numpy
import sys,numpy as np; sys.path.insert(0,'/home/claude/marion/k2/code'); import batman,k2pipe as G
RSUN,MSUN,GG=6.957e10,1.98847e33,6.6743e-8; RHOSUN=MSUN/(4/3*np.pi*RSUN**3)
def model(t,P,T0,k,b,rho,u1,u2,exp=G.EXP):
    aR=(GG*rho*RHOSUN*(P*86400)**2/(3*np.pi))**(1/3.)
    if b>=aR or b>1+k: return np.ones_like(t)
    m=batman.TransitParams(); m.t0=0.;m.per=P;m.rp=k;m.a=aR;m.inc=np.degrees(np.arccos(b/aR));m.ecc=0.;m.w=90.;m.u=[u1,u2];m.limb_dark='quadratic'; ph=(t-T0+P/2)%P-P/2
    return batman.TransitModel(m,ph,supersample_factor=7,exp_time=exp).light_curve(m)
def fit(t,r,w,P,T0,dur,R,eR,M,eM,k0,nw=36,ns=1800,seed=1,win=3.2):
    """t: BJD-2454833 (several campaigns allowed); r: flattened flux; w: 1/sigma^2. returns percentiles and chain"""
    rng=np.random.default_rng(seed); ph=(t-T0+P/2)%P-P/2; g=(w>0)&(np.abs(ph)<win*max(dur,0.03)+0.03); t,r,w=t[g],r[g],w[g]; cyc=np.round((t-T0)/P); mid=T0+P*np.round(np.median(cyc)); rho0=M/R**3; erho=rho0*np.hypot(eM/M,3*eR/R); s0=1/np.sqrt(w); Tb=max(t.max()-t.min(),P)
    def lnp(x):
        t0,p,lk,b,rho,q1,q2,lj=x; k=np.exp(lk)
        if not(0<=b<1+k and 0<q1<1 and 0<q2<1 and 0.003<k<0.5 and rho>0 and -1<lj<1.5) or abs(t0-mid)>0.5*max(dur,.04) or abs(p/P-1)>0.01: return -np.inf
        u1=2*np.sqrt(q1)*q2;u2=np.sqrt(q1)*(1-2*q2); y=model(t,p,t0,k,b,rho,u1,u2)-1; s=s0*np.exp(lj); c=(r-y-np.sum((r-y)*w)/w.sum()*0)/s; return -0.5*np.sum(np.minimum(c*c,25.)+2*np.log(s))-0.5*((rho-rho0)/erho)**2
    n=8; ep=0.2*max(dur,.02)*P/Tb; x=np.c_[mid+rng.normal(0,.003,nw),P+rng.normal(0,ep*.3,nw),np.log(k0)+rng.normal(0,.08,nw),rng.uniform(0,.7,nw),rho0*(1+rng.normal(0,.05,nw)),rng.uniform(.2,.6,nw),rng.uniform(.2,.6,nw),rng.normal(0,.03,nw)]; L=np.array([lnp(v) for v in x]); C=[];LL=[]
    for i in range(ns):
        for h in(0,1):
            a=np.arange(nw)[h::2]; o=np.arange(nw)[1-h::2]; z=((1+rng.random(len(a)))**2)/2; q=x[rng.choice(o,len(a))]; y=q+z[:,None]*(x[a]-q); l=np.array([lnp(v) for v in y]); acc=np.log(rng.random(len(a)))<(n-1)*np.log(z)+l-L[a]; x[a[acc]]=y[acc]; L[a[acc]]=l[acc]
        if i>=ns//2: C.append(x.copy()); LL.append(L.copy())
    C=np.concatenate(C); LL=np.concatenate(LL); k=np.exp(C[:,2]); aR=(GG*C[:,4]*RHOSUN*(C[:,1]*86400)**2/(3*np.pi))**(1/3.); s=np.sqrt(np.maximum((1+k)**2-C[:,3]**2,0))/aR/np.sqrt(np.maximum(1-(C[:,3]/aR)**2,1e-9)); T14=C[:,1]/np.pi*np.arcsin(np.clip(s,0,1))*24
    Rp=k*rng.normal(R,eR,len(k))/G.REARTH; f=lambda v:np.percentile(v,[50,16,84]); return dict(T0=f(C[:,0]),P=f(C[:,1]),k=f(k),b=f(C[:,3]),rho=f(C[:,4]),T14=f(T14),aR=f(aR),Rp=f(Rp),jit=f(np.exp(C[:,7])),lnLmax=float(LL.max()),best=C[LL.argmax()],chain=C[::20])
def free_density(t,r,w,P,T0,dur,R,M,k0,seed=2):
    """same fit without the density prior: does the transit length agree with this star?"""
    return fit(t,r,w,P,T0,dur,R,R*0.9,M,M*0.9,k0,seed=seed)
