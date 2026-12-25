# Marion Survey: size, orbit and shape of a signal from the survey's own light curves (Monte Carlo fit with the star's density as a prior)
import numpy as np, math
from numba import njit, prange
RE=0.0091577; DT=600./86400.
@njit(fastmath=True,cache=False)
def _loss(z,k,u1,u2):
    """share of light lost to a small dark disk at distance z from the star's centre"""
    n=1-u1/3-u2/6
    if z>=1+k: return 0.0
    if z<=1-k: mu=math.sqrt(max(1-z*z,0.0)); return k*k*(1-u1*(1-mu)-u2*(1-mu)**2)/n
    x=(z-1)/k; a=k*k*math.acos(max(-1.0,min(1.0,x)))-(z-1)*math.sqrt(max(k*k-(z-1)**2,0.0)); r=0.5*(max(z-k,0.0)+1.0); mu=math.sqrt(max(1-r*r,0.0)); return a/math.pi*(1-u1*(1-mu)-u2*(1-mu)**2)/n
@njit(fastmath=True,cache=False)
def _ll(p,t,y,w,ex,P0,T00,aR1,u1,u2):
    """p: k, b, dT0, dP, log density factor"""
    k,b,dT,dP,lr=p; 
    if not(0.003<k<0.3) or not(0<=b<1+k) or abs(lr)>1.0: return -1e30
    P=P0+dP; T0=T00+dT; aR=aR1*(P**(2.0/3.0))*math.exp(lr/3.0); q=2*math.pi/P; s=0.0; ci=b/aR
    if ci>=1: return -1e30
    for i in range(t.shape[0]):
        n=3 if ex[i]<0.01 else 7; m=0.0
        for j in range(n):
            tt=t[i]+ex[i]*((j+0.5)/n-0.5); ph=(tt-T0)/P; ph-=math.floor(ph+0.5); th=2*math.pi*ph
            if abs(ph)<0.25: z=aR*math.sqrt(math.sin(th)**2+(ci*math.cos(th))**2); m+=_loss(z,k,u1,u2)
        r=y[i]+m/n; s+=r*r*w[i]
    return -0.5*s
@njit(parallel=True,fastmath=True,cache=False)
def _walk(X0,lp0,t,y,w,ex,P0,T00,aR1,u1,u2,sP,sb,nst,seed):
    nw,nd=X0.shape; X=X0.copy(); lp=lp0.copy(); out=np.zeros((nst,nw,nd)); olp=np.zeros((nst,nw)); h=nw//2; np.random.seed(seed); acc=0
    for s in range(nst):
        for half in range(2):
            a=0 if half==0 else h; c=h if half==0 else 0; Z=np.zeros(h); Q=np.zeros((h,nd)); U=np.zeros(h)
            for i in range(h): z=((np.random.random()*(2.0**0.5-0.5**0.5)+0.5**0.5))**2; j=c+np.random.randint(h); Z[i]=z; U[i]=math.log(np.random.random()); Q[i]=X[j]+z*(X[a+i]-X[j])
            L=np.zeros(h)
            for i in prange(h): L[i]=_ll(Q[i],t,y,w,ex,P0,T00,aR1,u1,u2)-0.5*(Q[i,4]/sP)**2
            for i in range(h):
                if (nd-1)*math.log(Z[i])+L[i]-lp[a+i]>U[i]: X[a+i]=Q[i]; lp[a+i]=L[i]; acc+=1
        out[s]=X; olp[s]=lp
    return out,olp,acc/(nst*nw)
def data(pieces,P,T0,dur,beta=1.,wide=2.5,Dmax=None):
    """points near the dips, each dip measured against its own surroundings"""
    T=[];Y=[];W=[];E=[]
    for a,dt,n,res,sig in pieces:
        t=a+np.arange(n)*dt; g=sig>0; c=np.floor((t-T0)/P+.5); ph=t-T0-c*P; m=g&(np.abs(ph)<wide*dur+dt)
        if Dmax is not None: m&=res>-(Dmax+4.5*sig)
        T.append(t[m]);Y.append(res[m]);W.append(1/(sig[m]*beta)**2);E.append(np.full(m.sum(),dt))
    return [np.concatenate(x).astype('f8') for x in (T,Y,W,E)]
def fit(pieces,R,M,P,T0,dur,beta=1.,eR=.04,eM=.04,nst=6000,nw=48,seed=1,u=(.25,.28),dil=0.):
    t,y,w,ex=data(pieces,P,T0,dur,beta); # centre the clock on the middle of the data
    T00=T0+round((np.average(t,weights=w)-T0)/P)*P; aR1=4.2083*M**(1/3)/R; sr=3*math.hypot(eR,eM/3); rng=np.random.default_rng(seed); Tb=t.max()-t.min(); a0=y[np.abs((t-T00+P/2)%P-P/2)<dur/2.5]; w0=w[np.abs((t-T00+P/2)%P-P/2)<dur/2.5]; k0=math.sqrt(max(-(a0*w0).sum()/w0.sum(),1e-5)); best=None
    for b0 in (.1,.4,.6,.8):
        X=np.stack([k0*np.exp(rng.normal(0,.08,nw)),np.clip(b0+rng.normal(0,.06,nw),0,.95),rng.normal(0,dur/40,nw),rng.normal(0,dur*P/Tb/40,nw),rng.normal(0,sr/3,nw)],1); lp=np.array([_ll(x,t,y,w,ex,P,T00,aR1,*u)-.5*(x[4]/sr)**2 for x in X]); o,l,ac=_walk(X,lp,t,y,w,ex,P,T00,aR1,*u,sr,0.,400,seed); j=np.unravel_index(l.argmax(),l.shape)
        if best is None or l[j]>best[0]: best=(l[j],o[-1].copy(),l[-1].copy(),o[j].copy())
    o,l,ac=_walk(best[1],best[2],t,y,w,ex,P,T00,aR1,*u,sr,0.,nst,seed+1); S=o[nst//3:].reshape(-1,5); ll0=-.5*(y*y*w).sum(); g=np.random.default_rng(seed).normal(1,eR,len(S)); k,b=S[:,0],S[:,1]; aR=aR1*(P+S[:,3])**(2/3)*np.exp(S[:,4]/3); si=np.sqrt(np.maximum(1-(b/aR)**2,1e-9)); T14=(P/np.pi)*np.arcsin(np.minimum(1,np.sqrt(np.maximum((1+k)**2-b*b,0))/aR/si))*24; q=lambda v:np.percentile(v,[50,15.87,84.13])
    c=lambda v:(float(q(v)[0]),float(q(v)[2]-q(v)[0]),float(q(v)[0]-q(v)[1])); r=dict(P=c(P+S[:,3]),T0=c(T00+S[:,2]),k=c(k),Rp=c(k*R*g/RE*math.sqrt(1+dil)),b=c(b),T14=c(T14),aR=c(aR),rho=c(np.exp(S[:,4])),acc=float(ac),dchi=float(2*(l.max()-ll0)),npt=len(t),best=[float(x) for x in best[3]])
    # density left free: does the length of the dip agree with this star?
    X=o[-1].copy(); X[:,4]*=3; X=np.clip(X,[.004,0,-9,-9,-.95],[.29,.98,9,9,.95]); lp=np.array([_ll(x,t,y,w,ex,P,T00,aR1,*u) for x in X]); o2,l2,_=_walk(X,lp,t,y,w,ex,P,T00,aR1,*u,1e3,0.,nst//2,seed+2); r['rho_free']=c(np.exp(o2[nst//4:].reshape(-1,5)[:,4])); return r,S
def line(r): return f"P {r['P'][0]:.6f}+-{(r['P'][1]+r['P'][2])/2:.6f} d, T0 {r['T0'][0]:.4f}+-{(r['T0'][1]+r['T0'][2])/2:.4f}, size {r['Rp'][0]:.2f} +{r['Rp'][1]:.2f} -{r['Rp'][2]:.2f} Earths, b {r['b'][0]:.2f} +{r['b'][1]:.2f} -{r['b'][2]:.2f}, length {r['T14'][0]:.2f} h, density needed / star's {r['rho_free'][0]:.2f} +{r['rho_free'][1]:.2f} -{r['rho_free'][2]:.2f}, improvement in chi2 {r['dchi']:.0f}, acceptance {r['acc']:.2f}"
