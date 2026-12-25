"""does the depth grow with aperture (light lost off the star)?  d(ring)-d(core), error from the same difference at shifted clocks. Own pixels."""
import run_sig as rs
from run_sig import *
import pickle
def run(e):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    base=[own_campaign(e,c,ch[str(c)]) for c in cs]; V={}
    for r in (1.3,1.7,2.1,2.6,3.2,4.0):
        Q=[]
        for q in base:
            w=Camp(); w.__dict__.update(q.__dict__); ap=aperture(q.o,*ch[str(q.c)]['cen'],r); y=np.nansum(q.o.g[q.g]*ap,axis=(1,2)); w.med=np.median(y); w.y=y/w.med-1; w.ap=ap; Q.append(w)   # same good cadences and basis for every aperture
        V[r]=Q
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; ex=max(dur,1.5/24)+0.04; sh=np.arange(ex,P-ex,max(dur/2,0.02)); res={}
        for a in V:
            L=[]
            for q in V[a]:
                o=mk(q.t,q.y,q.A,q.good,dur,f'c{q.c}'); L.append(o)
            # fixed weights from the chosen aperture so that every radius uses the same weighting of dips
            if a==1.3: W=[o.seff for o in L]
            for o,w in zip(L,W): o.seff=w
            res[a]=(clock_fast(L,P,T0)[0][0],clock_fast(L,P,T0+sh)[0])
        s=f'#{r.no} {e}: '+' '.join(f'r{a}:{f0(res[a][0])}+-{f0(np.nanstd(res[a][1]))}' for a in res); t=[]
        for a,b in ((2.6,1.3),(3.2,1.7),(4.0,2.1)):
            d=res[a][0]-res[b][0]; n=res[a][1]-res[b][1]; t.append(f'r{a}-r{b}: {f0(d)}+-{f0(np.nanstd(n))} ({d/np.nanstd(n):+.1f}s)')
        print(s+' | '+' ; '.join(t),flush=True)
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
