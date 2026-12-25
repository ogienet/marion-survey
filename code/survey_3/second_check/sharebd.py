"""list D: the same time and length on other stars of the same campaign part, in my pixel-share curves (free centre +-0.03 d for the listed star only)"""
from twod import *
from share2 import pool
OUT={}
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=[b[2] for b in R['dips']]; col=[]; txt=[]
    for i,(t,c) in enumerate(zip(ts,cl)):
        rows=[]
        for k,q in pool(c):
            if k==e: continue
            l=pld.pset([q],H/24)[0]; z,s,ok=strength(l,()); j=int(round((t-l.tc[0])/l.step))
            if 0<=j<len(z) and np.isfinite(z[j]): rows.append((k,float(z[j]),float(-l.N[j]/l.D[j]),q.scat))
        Z=np.array([r[1] for r in rows]); quiet=[r for r in rows if r[3]<1.8e-4]; D_=np.array([r[2] for r in quiet]); txt.append(f"dip {i+1} (C{c} {t:.3f}, {H} h): {len(rows)} stars, mean {Z.mean():+.2f} rms {Z.std():.2f}, >=3 sigma dips {int((Z>=3).sum())}, brightenings {int((Z<=-3).sum())}; the {len(quiet)} quiet ones in ppm: "+' '.join(f"{r[0]}:{r[2]*1e6:.0f}({r[1]:+.1f})" for r in quiet)); col.append([(r[0],r[1],r[2],r[3]) for r in rows])
    OUT[no]=col; print(f'#{no} {e}: '+'\n      '.join(txt),flush=True)
pickle.dump(OUT,open(B+'out/sharebd.pkl','wb'))
