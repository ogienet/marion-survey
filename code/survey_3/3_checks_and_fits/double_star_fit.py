
import numpy as np,batman,json,glob,time
from scipy.optimize import least_squares
def lcs(e,grp):
    out={}
    for d in sorted(glob.glob(f'/home/claude/marion/{grp}/data/cl/c*')):
        ep=np.load(d+'/epic.npy'); i=np.where(ep==e)[0]
        if len(i):
            for v in 'ES': out.setdefault(v,[]).append((np.array(np.load(d+'/T.npy',mmap_mode='r')[i[0]]),np.array(np.load(d+f'/r{v}.npy',mmap_mode='r')[i[0]]),np.array(np.load(d+f'/w{v}.npy',mmap_mode='r')[i[0]])))
    return {v:tuple(np.concatenate([q[k] for q in x]) for k in range(3)) for v,x in out.items()}
Lk=lcs(236344753,'k2e'); DT=.0204335981; P0=33.84; sA=1/(1+10**(-.4*(11.281-10.914))); res={}
for star,Rs,Ms,share in (('brighter',.80,.83,sA),('fainter',.75,.78,1-sA)):
    aR=4.2083*Ms**(1/3.)*P0**(2/3.)/Rs
    for v in 'ES':
        t,r,w=[np.asarray(a,float) for a in Lk[v]]; ok=np.isfinite(r)&(w>0); t,r,w=t[ok],r[ok],w[ok]; k1=np.abs(t-2835.84)<.42; k2=np.abs(t-2869.68)<.42; tt=np.concatenate([t[k1],t[k2]]); rr=np.concatenate([r[k1],r[k2]]); ww=np.sqrt(np.concatenate([w[k1],w[k2]])); n1=k1.sum(); par=batman.TransitParams(); par.per=P0; par.a=aR; par.ecc=0; par.w=90; par.u=[.50,.18]; par.limb_dark='quadratic'; par.rp=.02; par.inc=90; par.t0=0
        x1=t[k1]-2835.84; x2=t[k2]-2869.68; ref=np.concatenate([x1,x2]); g=np.linspace(-.5,.5,501); bm=batman.TransitModel(par,g,supersample_factor=7,exp_time=DT)
        def resid(p):
            d1,d2,k,b,a1,s1,a2,s2=p; par.rp=float(np.clip(k,.002,.2)); par.inc=np.degrees(np.arccos(min(1.,abs(b)/aR))); m=bm.light_curve(par)-1
            f=np.concatenate([np.interp(x1-d1,g,m)+(a1+s1*x1*10)*1e-6,np.interp(x2-d2,g,m)+(a2+s2*x2*10)*1e-6]); return (rr-f)*ww
        best=None
        for b0 in (.1,.4,.7,.85):
            q=least_squares(resid,[0,0,.0215,b0,0,0,0,0],x_scale=[.01,.01,.002,.2,20,20,20,20],diff_step=1e-3); best=q if best is None or q.cost<best.cost else best
        c2=2*best.cost; sc=np.sqrt(c2/(len(rr)-8)); rng=np.random.default_rng(1); p=best.x.copy(); cur=-c2/2/sc**2; st=np.array([.002,.002,.0004,.12,12,12,12,12])*.6; ch=[]; acc=0
        for i in range(40000):
            q=p+st*rng.normal(size=8); q[3]=abs(q[3]); l=-(resid(q)**2).sum()/2/sc**2 if q[3]<1.02 and .01<q[2]<.06 else -np.inf
            if np.log(rng.random())<l-cur: p,cur=q,l; acc+=1
            ch.append(p.copy())
        ch=np.array(ch[8000:]); P=33.84+ch[:,1]-ch[:,0]; Rp=ch[:,2]/np.sqrt(share)*109.1*Rs*(1+.04*rng.normal(size=len(ch))); k=ch[:,2]; b=ch[:,3]; T14=P0/np.pi*24*np.arcsin(np.clip(np.sqrt(np.clip((1+k)**2-b**2,0,None))/aR,0,1)); pr=lambda a:[round(float(x),5) for x in np.percentile(a,[50,16,84])]
        res[star+'_'+v]=dict(P=pr(P),T1=pr(2835.84+ch[:,0]+2454833),k=pr(k),b=pr(b),Rp=pr(Rp),T14=pr(T14),scatter=round(sc,2),acc=round(acc/40000,2)); print(star,v,res[star+'_'+v],flush=True)
json.dump(res,open('/home/claude/marion/final/double_star_fit.json','w'),indent=0)
