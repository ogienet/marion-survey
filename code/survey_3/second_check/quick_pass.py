import run_sig as rs
from run_sig import *
import pickle
want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
for e in want:
    T=time.time()
    try: R=analyse_star(e)
    except Exception as ex:
        import traceback; traceback.print_exc(); continue
    for r in R['res']: pickle.dump(r,open(f"{B}out/sig{r['no']:02d}.pkl",'wb'))
    # save provisional rows at once
    f=B+'out/quick_table.csv'; rows=[]
    for r in R['res']:
        o,s,g=r['own'],r['sff'],r['g']; rows.append(dict(no=r['no'],epic=e,period_d=r['P'],campaigns=r['camps'],n_dips=o['ndips'],depth_own_ppm=round(o['depth']*1e6),err_own=round(o['err']*1e6),sigma_own=round(o['sig'],1),depth_sff_ppm=round(s['depth']*1e6),sigma_sff=round(s['sig'],1),deepest_other_ppm=round(o['deepest_other']*1e6),n_other=o['n_other'],odd_even_sigma=round(g['oe'],1)))
    d=pd.DataFrame(rows)
    if os.path.exists(f): d0=pd.read_csv(f); d=pd.concat([d0[~d0.no.isin(d.no)],d]).sort_values('no')
    d.to_csv(f,index=False)
    print(f'   -- {e} done in {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
