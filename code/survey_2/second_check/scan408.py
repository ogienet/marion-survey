"""near the claimed clock: best period and time in the best-weight curve and K2SFF, depth in thirds for claimed and best clock, single dips"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib
from place2 import EX
for no in [int(x) for x in sys.argv[1:]]:
    e=int(LIST[LIST.no==no].epic.iloc[0])
    with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=40)
    rows=list(LIST[LIST.epic==e].itertuples()); r=[x for x in rows if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows if x.no!=no]+EX.get(e,[]); out,W,L0=ret[no]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in camps(r)]
    mk_=lambda q: lcset(q,dur,oth) if oth else lcset(q,dur)
    Ls={'weighted':mk_(W),'aperture':L0,'sff':mk_(S)}
    def third(L,P,T):
        ev=dips(L,P,T,1.0); t=np.array([a[2] for a in ev]); x=np.array([a[3] for a in ev]); q=np.array([a[4] for a in ev]); return ' '.join('%s+-%s'%tuple(f0(z) for z in wmean(x[k],q[k])) for k in np.array_split(np.argsort(t),3))
    for lab,L in Ls.items():
        span=L[-1].tc[-1]-L[0].tc[0]; Tm=T0+round((L[0].tc[0]+span/2-T0)/P)*P; best=(-9,)
        for p in np.arange(P-1.6*dur*P/span,P+1.6*dur*P/span,0.1*dur*P/span):
            off=np.arange(-0.06,0.0601,0.005); a,b,_=clock_fast(L,p,Tm+off); z=np.nan_to_num(a/b,nan=-9); j=int(np.argmax(z))
            if z[j]>best[0]: best=(float(z[j]),float(p),float(off[j]),float(a[j]))
        c=clock_fast(L,P,Tm); print(f"#{no} {lab}: claimed clock depth {f0(c[0][0])} z {c[0][0]/c[1][0]:.1f} thirds {third(L,P,Tm)} | best near it P {best[1]:.5f} (claimed {P}) shift at mid campaign {best[2]*24:+.1f} h depth {f0(best[3])} z {best[0]:.1f} thirds {third(L,best[1],Tm+best[2])}",flush=True)
    print('    single dips (weighted, claimed clock):',' '.join(f"{a[2]:.1f}:{a[3]*1e6:.0f}+-{a[4]*1e6:.0f}" for a in dips(Ls['weighted'],P,T0,1.0)))
