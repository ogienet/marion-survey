"""standard pass over all lines: own photometry and K2SFF, other clocks, odd/even, campaigns, thruster phase; plus the exact joint fit and its own set of shifted clocks"""
import run_sig as rs
from run_sig import *
import pickle
for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
    T=time.time()
    try: R=analyse_star(e,rand=1000)
    except Exception as ex:
        import traceback; traceback.print_exc(); continue
    rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    for i,r in enumerate(R['res']):
        P,T0,dur=sigs[i]; oth=others(sigs,i); s=''
        for lab,qs in (('own',R['own']),('sff',R['sff'])):
            L=lcset(qs,dur,oth) if oth else lcset(qs,dur); a=exact(L,P,r['Tb'],dur); ex=max(dur,1.5/24)+0.04; n=min(120,max(20,int((P-2*ex)/max(dur/2,0.02)))); sh=np.linspace(ex,P-ex,n)
            nul=np.array([exact(L,P,T0+x,dur)[0] for x in sh]); nul=nul[np.isfinite(nul)]; r['exact_'+lab]=dict(d=a[0],e=a[1],camp=a[2],err=float(np.std(nul)),n=len(nul),mx=float(nul.max()),mean=float(nul.mean()))
            s+=f" {lab}: {f0(a[0])}+-{f0(np.std(nul))} ({a[0]/np.std(nul):.1f}s) mean of others {f0(nul.mean())} deepest {f0(nul.max())} of {len(nul)} |"
        print(f"  joint #{r['no']}"+s,flush=True)
        pickle.dump(r,open(f"{B}out/sig{r['no']}.pkl",'wb'))
    print(f'   -- {e} done in {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
