# Marion Survey: add fake planets to real light curves and see which come back
import numpy as np
REARTH=0.0091577
def draw(rng,s,mode='gen'):
    """s: star row. general mode: log-uniform periods 0.25 to 35 d; hz mode: inside the star's habitable zone"""
    if mode=='hz': lo,hi=float(s.P_rv),min(float(s.P_mg),62.); P=float(np.exp(rng.uniform(np.log(lo),np.log(max(hi,lo*1.1))))); Rp=float(rng.uniform(0.9,2.2))
    else: P=float(np.exp(rng.uniform(np.log(.25),np.log(35.)))); Rp=float(rng.uniform(0.7,2.2))
    return dict(P=P,Rp=Rp,b=float(rng.uniform(0,0.9)),ph=float(rng.random()))
def model(q,R,M):
    """smooth trapezoid with the depth and length of a dark disk crossing a limb-darkened star"""
    k=q['Rp']*REARTH/R; a=4.2083*M**(1/3)*q['P']**(2/3)/R; b=q['b']; P=q['P']
    si=np.sqrt(max(1-(b/a)**2,1e-6)); T=P/np.pi*np.arcsin(min(1,np.sqrt(max((1+k)**2-b*b,0))/a/si)); x=(1-k)**2-b*b; F=P/np.pi*np.arcsin(min(1,np.sqrt(x)/a/si)) if x>0 else 0.0
    mu=np.sqrt(max(1-b*b,0)); u1,u2=0.25,0.28; ld=(1-u1*(1-mu)-u2*(1-mu)**2)/(1-u1/3-u2/6); dep=k*k*ld; T0=2000.+q['ph']*P; q.update(T14=T,T23=F,depth=dep,T0=T0)
    def f(t,dt):
        n=1 if dt<0.01 else 5; out=0        # 30-minute points are smeared
        for o in ((np.arange(n)+.5)/n-.5)*dt: x=np.abs((t+o-T0+P/2)%P-P/2); out=out+np.clip((T/2-x)/max((T-F)/2,1e-4),0,1)
        return -(dep*out/n)
    return f
def expected(q,pieces):
    """white-noise strength the fake planet should have in this star's own data"""
    D=0.; n=0
    for a,dt,m,res,sig in pieces:
        t=a+np.arange(m)*dt; g=sig>0; x=np.abs((t-q['T0']+q['P']/2)%q['P']-q['P']/2); sh=np.clip((q['T14']/2-x)/max((q['T14']-q['T23'])/2,1e-4),0,1); D+=float((sh[g]**2/sig[g]**2).sum()); c=np.floor((t[g&(x<q['T14']/2)]-q['T0'])/q['P']+.5); n+=len(np.unique(c))
    return q['depth']*np.sqrt(D),n
def found(q,rec,Tb):
    for r in rec:
        for f in (1,2,.5):
            if abs(r['P']*f/q['P']-1)<max(2e-4,0.5*q['T14']/Tb):
                n=round((r['T0']-q['T0'])/q['P']); d2=abs(r['T0']-(q['T0']+n*q['P'])); p=min(q['P'],r['P']); d=abs((r['T0']-q['T0']+p/2)%p-p/2)
                if d<0.08 or d2<0.08: return r,f
    return None,0
