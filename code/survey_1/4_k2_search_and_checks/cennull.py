# empirical false-alarm rate of the centroid offset: the same star, the same series, but at 200 wrong phases of each period (avoiding every real transit)
import sys,os,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,cen,cenall as A; EXP=0.0204335981
def null(e,k,camps,n=200,seed=1):
    rng=np.random.default_rng(seed); O={c:pickle.load(open(A.O+f'{e}_{c}.pkl','rb')) for c in camps}; ephs=next(iter(O.values()))['ephs']; P,T0,du=ephs[k]; q={c:pickle.load(open(V.O+f'{e}_{c}.pkl','rb')) for c in camps}; dep={c:V.meas(q[c],k)['all'] for c in camps}; dep={c:(v['depth'] if v else np.nan) for c,v in dep.items()}
    def stat(ph):
        W=np.zeros((2,2)); v=np.zeros(2); used=0
        for c,o in O.items():
            d=dep[c]; best=None
            for rad,r in o['r'].items():
                t=o['t']; out=[]
                for ax in('x','y'):
                    z,u=r[ax]; ok=u.copy() if ph!=0 else np.ones(len(t),bool)
                    if ph!=0:   # leave out every cadence inside a real transit of any planet
                        for p,t0,dd in ephs: ok&=np.abs((t-t0+p/2)%p-p/2)>0.5*dd+0.5*EXP
                    m=cen.loc.measure(t,np.where(ok,z,np.nan),u&ok,[(P,T0+ph*P,du)]); out.append((np.nan,np.nan) if m is None else (-m[0],m[1]))
                a,b=out
                if not np.isfinite(a[1]+b[1]): continue
                s=np.array([-a[0]/d,-b[0]/d]); es=np.array([a[1]/d,b[1]/d]); best=(s,es) if best is None or np.hypot(*es)<np.hypot(*best[1]) else best
            if best is None: continue
            s,es=best; C=o['A']@np.diag(es**2)@o['A'].T; I=np.linalg.inv(C); W+=I; v+=I@(o['A']@s); used+=1
        if not used: return np.nan
        p=np.linalg.solve(W,v); return float(p@W@p)
    real=stat(0.); x=np.array([stat(f) for f in rng.uniform(.04,.96,n)]); x=x[np.isfinite(x)]; print(f"{e} P {P:.4f}: real chi2 {real:.1f}; at {len(x)} wrong phases median {np.median(x):.2f} (expected 1.39), 90% {np.quantile(x,.9):.1f} (4.6), 95% {np.quantile(x,.95):.1f} (6.0), share at least as large as the real one {np.mean(x>=real)*100:.0f}%",flush=True); return real,x
if __name__=='__main__':
    for a in sys.argv[1:]:
        e=int(a); cs=sorted(int(f.split('_')[1][:-4]) for f in os.listdir(A.O) if f.startswith(f'{e}_')); E=pickle.load(open(A.O+f'{e}_{cs[0]}.pkl','rb'))['ephs']
        for k in range(len(E)): null(e,k,cs)
