"""list B: strength (calibrated) of a dip of the same length at the same time on all other stars of the campaign that I have (pixel-share curves); known clocks of those stars are not cut out"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
from share2 import pool
OUT={}
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=[b[2] for b in R['dips']]; rows=[]
    for k,q in pool(c):
        if k==e: continue
        l=pld.pset([q],H/24)[0]; z,s,ok=strength(l,()); v=[]
        for t in ts:
            i=int(round((t-l.tc[0])/l.step)); v.append(float(z[i]) if 0<=i<len(z) and np.isfinite(z[i]) else np.nan)
        rows.append((k,v,q.scat))
    rows=rows[:16]; Z=np.array([r[1] for r in rows]); OUT[no]=dict(stars=[r[0] for r in rows],z=Z); n=np.sum(np.isfinite(Z),0); print(f"#{no} C{c} {H} h, {len(rows)} other stars: "+' | '.join(f"dip {i+1}: mean {np.nanmean(Z[:,i]):+.2f}, rms {np.nanstd(Z[:,i]):.2f}, sum/sqrt n {np.nansum(Z[:,i])/np.sqrt(max(1,n[i])):+.1f}, >=3 sigma dips {int(np.nansum(Z[:,i]>=3))}, brightenings {int(np.nansum(Z[:,i]<=-3))}: "+' '.join(f'{x:+.1f}' for x in Z[:,i]) for i in range(len(ts))),flush=True)
old=pickle.load(open(B+'out/shareb.pkl','rb')) if os.path.exists(B+'out/shareb.pkl') else {}; old.update(OUT); pickle.dump(old,open(B+'out/shareb.pkl','wb'))
