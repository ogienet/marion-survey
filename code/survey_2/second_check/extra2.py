"""unlisted dip clocks that only the best-weight curve shows: refine (P, T0, length) there, check in the aperture curve and K2SFF, write them to extra_<star>.json"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib
from place2 import EX
X0={428:3.7597,429:11.3330,408:5.1286,409:12.0769}
for no in [int(x) for x in sys.argv[1:]]:
    P0=X0[no]; e=int(LIST[LIST.no==no].epic.iloc[0])
    with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=40)
    rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; msk=sigs+EX.get(e,[]); out,W,L0=ret[no]; own=[own_campaign(e,c,CH[str(e)][str(c)]) for c in camps(rows[0])]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in camps(rows[0])]
    span=W[-1].t[-1]-W[0].t[0]; best=(-9,)
    for dh in (0.6,0.9,1.3,1.8,2.4,3.2):
        L=lcset(W,dh/24,msk); a0=L[0].tc[0]
        for p in np.arange(P0*0.995,P0*1.005,P0*(dh/24/5)/span):
            T=np.arange(a0,a0+p,0.01); a,b,n=clock_fast(L,p,T); z=np.where(n>=3 if span/p>=3.5 else n>=2,np.nan_to_num(a/b,nan=-9),-9); j=int(np.argmax(z))
            if z[j]>best[0]: best=(float(z[j]),float(p),float(T[j]),dh,float(a[j]),int(n[j]))
    z,p,T,dh,d,n=best; s=f"star of #{no} {e}: unlisted clock P {p:.5f} T0 {T:.3f} length {dh} h, best-weight depth {f0(d)} z {z:.1f} n {n};"
    for lab,qs in (('weighted',W),('aperture',own),('sff',S)):
        L=lcset(qs,dh/24,msk); a=stats(L,p,T,dh/24,300); s+=f" {lab} {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s, deepest other {f0(a['deepest_other'])});"
    r=[x for x in rows if x.no==no][0]; k=np.arange(0,int((W[-1].t[-1]-r.t0_bkjd)/r.period_d)+1); t=r.t0_bkjd+k*r.period_d; sep=((t-T+p/2)%p-p/2)*24; s+=f" claimed dips that fall on it: {(np.abs(sep)<(r.dur_h+dh)/2).sum()} of {len(t)}; ratio {p/r.period_d:.4f}"
    print(s,flush=True); (json.dump([p,T,dh/24],open(f"{B}out/extra_{e}.json",'w')) if no!=409 else None)
