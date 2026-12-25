"""same as search.py but only periods within a factor 1.6 of the claim (like with like: similar number of dips); claimed dips cut out; counts of noise clocks as strong as the claim"""
import run_sig as rs
from run_sig import *
from search import scan,pack
import pickle
EXTRA={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()} if os.path.exists(B+'out/extra.json') else {}
def rng_search(L,dur,lo,hi,nmin=3):
    T=L[-1].tc[-1]-L[0].tc[0]; r=(dur/2)/T; n=int(np.log(hi/lo)/r); Ps=lo*np.exp(np.arange(n)*r); a=pack(L)
    return Ps,scan(Ps,a[0],a[1],a[2],L[0].step,a[3],a[4],a[5],max(0.01,dur/5),nmin)
def run(e,extra=True):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ex=EXTRA.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]+ex; out={}; s=''
        for lab,qs in (('own',own),('sff',S)):
            L0=lcset(qs,dur,oth) if oth else lcset(qs,dur); d,er,n=clock_fast(L0,P,T0+np.arange(-0.03,0.0301,0.005)); zc=float(np.nanmax(d/er))
            M=lcset(qs,dur,sigs+ex); Ps,(zd,za,p1,p2)=rng_search(M,dur,P/1.6,P*1.6); j=np.argmax(zd); k=np.argmax(za)
            # number of distinct noise peaks (separated by >0.3 %) at least as strong as the claim
            def npk(z):
                w=np.where(z>=zc)[0]; return 0 if len(w)==0 else 1+int((np.diff(np.log(Ps[w]))>0.003).sum())
            out[lab]=dict(z=zc,anti=float(za[k]),Pa=float(Ps[k]),dip=float(zd[j]),Pd=float(Ps[j]),Td=float(p1[j]),na=npk(za),nd=npk(zd),nP=len(Ps),z99=float(np.percentile(np.r_[za,zd],99.9)))
            o=out[lab]; s+=f" {lab.upper()} claim z {o['z']:.1f} | best brightening {o['anti']:.1f} (P {o['Pa']:.3f}), best other dip {o['dip']:.1f} (P {o['Pd']:.4f}, T0 {o['Td']:.3f}); noise clocks >= claim: {o['na']}+{o['nd']} |"
        print(f"#{r.no} {e} P={P}:"+s,flush=True); pickle.dump(out,open(f"{B}out/range{r.no:02d}.pkl",'wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
