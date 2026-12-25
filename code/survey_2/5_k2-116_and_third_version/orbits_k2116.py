# Marion Survey, Data Release 2: can four planets like those of K2-116 live side by side? (REBOUND 5.2.5, Rein & Liu 2012; Rein & Tamayo 2015)
# usage: python orbits_k2116.py <seed> <mass factor> <largest starting eccentricity> <orbits of the inner planet>
# masses: Earth masses = radius^3.45, for solid planets smaller than Earth; angles and eccentricities at random; stops when an orbit changes by 5% or an eccentricity passes 0.12
import rebound,numpy as np,sys,json,time
P=np.array([3.2288,4.0051,4.6557,5.6190]); R=np.array([.606,.662,.70,.604]); Ms=.702; k,fac,emax,norb=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); g=np.random.default_rng(k)
s=rebound.Simulation(); s.units=('day','AU','Msun'); s.add(m=Ms)
for p,r in zip(P,R): s.add(m=fac*r**3.45*3.003e-6,P=p,e=g.uniform(0,emax),omega=g.uniform(0,6.283),l=g.uniform(0,6.283),inc=g.normal(0,.008),Omega=g.uniform(0,6.283))
s.move_to_com(); s.integrator='whfast'; s.dt=P[0]/20
a0=np.array([o.a for o in s.orbits()]); T=norb*P[0]; ok=True; emx=0; t0=time.time(); nn=60; tt=0
for i in range(1,nn+1):
    s.integrate(T*i/nn,exact_finish_time=0); O=s.orbits(); a=np.array([o.a for o in O]); e=np.array([o.e for o in O]); emx=max(emx,float(e.max())); tt=T*i/nn/P[0]
    if not np.all(np.isfinite(a)) or np.any(np.abs(a/a0-1)>.05) or np.any(e>.12): ok=False; break
print(json.dumps(dict(seed=k,fac=fac,emax=emax,orbits=tt,ok=ok,emx=emx,da=float(np.max(np.abs(a/a0-1))),sec=round(time.time()-t0,1))),flush=True)
