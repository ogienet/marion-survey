"""same clock (same length) on other stars of the same campaign, in my pixel-share curves of this and the earlier rounds; error = scatter at shifted clocks.  usage: share2.py [no ...]"""
import run_sig as rs, pld, pickle, glob
from run_sig import *
DIR=[B+'out/','/home/claude/skeptic/k2e/out/','/home/claude/skeptic/k2o/out/']; POOL={}
def pool(c):
    if c in POOL: return POOL[c]
    v=[]; seen=set()
    for d in DIR:
        for f in sorted(glob.glob(d+'Q_*.pkl')):
            e=int(os.path.basename(f)[2:-4])
            if e in seen: continue
            seen.add(e)
            try: q=[x for x in pickle.load(open(f,'rb')) if x.c==c]
            except Exception: continue
            if q and np.isfinite(getattr(q[0],'scat',np.nan)): v.append((e,q[0]))
    v.sort(key=lambda a:a[1].scat); POOL[c]=v; return v
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.no]
    for no in want:
        r=[x for x in LIST.itertuples() if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24
        for c in camps(r):
            Z=[]
            for e,q in pool(c):
                if e==int(r.epic) or len(Z)>=8: continue
                L=pld.pset([q],dur); N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]
                if len(d0)<4 or not np.isfinite(N['claim'][0]): continue
                er=1.4826*np.median(np.abs(d0-np.median(d0))); er=max(er,N['claim'][1]*0.7); Z.append((e,N['claim'][0]/er))
            z=np.array([a[1] for a in Z]); print(f"#{no} C{c} P={P}: {len(Z)} other stars, mean {z.mean():+.2f} rms {z.std():.2f} sum/sqrt n {z.sum()/np.sqrt(len(z)):+.1f} | "+' '.join(f'{a}:{b:+.1f}' for a,b in Z),flush=True)
