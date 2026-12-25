"""weak or empty lines: let period and time move a little (dip may slide by up to +-1.6 dip lengths over the campaign, +-1 h in time), the same freedom for ~100 other clocks of the same star; then the place again at the refined clock"""
import run_sig as rs
from run_sig import *
import place2, pos3, io, contextlib, pickle
from place2 import EX
def grid(L,P,Tm,dur,span):
    best=(-9.,)
    off=np.arange(-0.04,0.0401,0.005)
    for p in np.arange(P-1.6*dur*P/span,P+1.6001*dur*P/span,0.16*dur*P/span):
        a,b,_=clock_fast(L,p,Tm+off); z=np.nan_to_num(a/b,nan=-9); j=int(np.argmax(z))
        if z[j]>best[0]: best=(float(z[j]),float(p),float(Tm+off[j]),float(a[j]))
    return best
for no in [int(x) for x in sys.argv[1:]]:
    e=int(LIST[LIST.no==no].epic.iloc[0])
    try:
        with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=40)
        rows=list(LIST[LIST.epic==e].itertuples()); r=[x for x in rows if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows if x.no!=no]+EX.get(e,[]); out,W,L0=ret[no]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in camps(r)]
        mk_=lambda q: lcset(q,dur,oth) if oth else lcset(q,dur); Pw=None
        for lab,L in (('weighted',mk_(W)),('aperture',L0),('sff',mk_(S))):
            span=L[-1].tc[-1]-L[0].tc[0]; Tm=T0+round((L[0].tc[0]+span/2-T0)/P)*P; b=grid(L,P,Tm,dur,span); ex=max(2.6*dur,2.5/24)+0.05; ph=np.linspace(ex,P-ex,min(100,max(12,int((P-2*ex)/max(dur/2,0.03))))); o=np.array([grid(L,P,Tm+x,dur,span) for x in ph]); N=nullscan(L,b[1],b[2],dur); d0=N['d0'][np.isfinite(N['d0'])]; s=float(np.std(d0))
            if lab=='weighted': Pw=(b[1],b[2]-round((b[2]-T0)/P)*b[1])
            print(f"#{no} {lab}: refined P {b[1]:.5f} (claimed {P}), z {b[0]:.1f}, depth {f0(b[3])}+-{f0(s)} = {b[3]/s:.1f}s; same freedom at {len(ph)} other clocks: max z {o[:,0].max():.1f}, as strong {(o[:,0]>=b[0]).mean()*100:.0f}%, median {np.median(o[:,0]):.1f}",flush=True)
        if no in (407,408,405):
            for m in (rs,place2,pos3): m.LIST=m.LIST.copy()
            T1=Pw[1]
            for m in (rs,place2,pos3): m.LIST.loc[m.LIST.no==no,['period_d','t0_bkjd']]=[Pw[0],T1]
            globals()['LIST'].loc[globals()['LIST'].no==no,['period_d','t0_bkjd']]=[Pw[0],T1]
            print(f'   place at the refined clock P {Pw[0]:.5f} T0 {T1:.3f}:'); place2.run(e,nos=[no],keep=False,nn=500); pos3.go(no)
    except Exception as ex:
        import traceback; traceback.print_exc()
