"""for every line: depth half a period away (and at 1/3, 2/3) in the aperture curve, the pixel-weighted curve and K2SFF; depth in thirds of the data; dips with full coverage only.
usage: half_all.py epic ..."""
import run_sig as rs
from run_sig import *
import place2, io, contextlib, pickle
for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
    T=time.time()
    try:
        with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,keep=False,nn=40)
        rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in cs]
        for i,r in enumerate(rows):
            P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]; out,W,L0=ret[int(r.no)]; res={}
            s=f"#{r.no} {e} P={P}:"
            for lab,L in (('own',L0),('weighted',lcset(W,dur,oth) if oth else lcset(W,dur)),('sff',lcset(S,dur,oth) if oth else lcset(S,dur))):
                N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; er=float(np.std(d0)); Tb=T0+N['claimr'][2]; off=np.arange(-.03,.0301,.005)
                h=clock_fast(L,P,Tb+P/2+off); hz=np.nan_to_num(h[0]/h[1],nan=-99); j=int(np.argmax(hz)); ph=N['ph']/P; far=(np.abs(ph-.5)*P>dur+.03)&(N['zr']>-50); rk=float((N['zr'][far]>=hz[j]).mean())
                a3=clock_fast(L,P,Tb+P/3)[0][0]; b3=clock_fast(L,P,Tb+2*P/3)[0][0]
                res[lab]=dict(d=N['claimr'][0],er=er,half0=float(h[0][len(off)//2]),half=float(h[0][j]),share=rk,n=int(N['claim'][2]),deep=float(np.nanmax(N['dr'][N['zr']>-50])))
                s+=f" {lab} {f0(N['claimr'][0])}+-{f0(er)} | half {f0(h[0][len(off)//2])} (best near {f0(h[0][j])}, {h[0][j]/er:.1f}s, {rk*100:.0f}% of other clocks as strong) 1/3 {f0(a3)} 2/3 {f0(b3)} ;"
                if lab=='weighted':
                    ev=dips(L,P,Tb,1.0); t=np.array([a[2] for a in ev]); x=np.array([a[3] for a in ev]); q=np.array([a[4] for a in ev]); o_=np.argsort(t); th=np.array_split(o_,3) if len(ev)>=3 else [o_]
                    s+=' thirds '+' '.join('%s+-%s'%tuple(f0(z) for z in wmean(x[k],q[k])) for k in th)+' ;'
            print(s,flush=True); pickle.dump(res,open(f"{B}out/half{r.no}.pkl",'wb'))
    except Exception as ex:
        import traceback; traceback.print_exc()
