"""fully blind repeated search of every star in the PLD curve: strongest dip clock at any period 0.45-36 d and three dip lengths, refine, cut out, search again. The list is used only afterwards, to say which clock it is."""
import run_sig as rs
from run_sig import *
import pld, pickle
from tests import lsearch
def refine(Q,P0,Tz,dur0,cut):
    T=max(q.t[-1] for q in Q)-min(q.t[0] for q in Q); tm=Tz; best=(0,)
    for dh in sorted(set([0.5,0.8,1.2,1.7,2.3,3.0,4.0,5.5,7.0])):
        if dh/24>0.3*P0: continue
        L=pld.pset(Q,dh/24,cut or None)
        for P in P0*(1+np.linspace(-1,1,121)*min(0.004,0.09*P0/T/1.0)):
            off=np.arange(-.09,.0901,.005); off=off[np.abs(off)<P/3]; d,u,n=clock_fast(L,P,Tz+off); z=np.nan_to_num(d/u,nan=-9); j=int(np.argmax(z))
            if z[j]>best[0]: best=(float(z[j]),float(P),float(Tz+off[j]),dh,float(d[j]),int(n[j]))
    return best
def run(e):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in cs]; cut=[]; out=[]; hi=min(42.,max(q.t[-1]-q.t[0] for q in Q)/2.05)
    for it in range(7):
        b=None
        for dh in ((0.6,1.2,2.2,3.8,6.5) if max(q.t[-1] for q in Q)-min(q.t[0] for q in Q)<100 else (1.2,2.2,3.8,6.5)):
            L=pld.pset(Q,dh/24,cut or None)
            for lo_,hi_,nm in (((0.2,1.0,8),(1.0,hi,3),(hi,42.,2)) if dh<1.5 else ((1.0,hi,3),(hi,42.,2))):
                if hi_<=lo_*1.02: continue
                a=lsearch(L,dh/24,lo_,hi_,nmin=nm); 
                if nm==2: a['z']-=1.0      # two dips only: many more independent trials and no repeat to check
                if b is None or a['z']>b['z']: b=dict(a,dh=dh)
        z,P,T0,dh,d,n=refine(Q,b['P'],b['T'],b['dh']/24,cut); L=pld.pset(Q,dh/24,cut or None); s=stats(L,P,T0,dh/24,200); F=lcset(S,dh/24,cut or None); a=clock_fast(F,P,T0); sf=stats(F,P,T0,dh/24,0); ev=clock(L,P,T0)[2]; dd=np.array([x[3] for x in ev]); uu=np.array([x[4] for x in ev]); od=np.argsort(-dd/uu**2); w=wmean(dd[od[1:]],uu[od[1:]]) if len(dd)>1 else (np.nan,np.nan)
        T0f=min(q.t[0] for q in Q); T0n=T0+np.ceil((T0f-T0)/P)*P; m='unlisted'
        for r in rows:
            for f,nm in ((1,''),(2,' (twice its period)'),(.5,' (half its period)'),(3,' (3x)'),(1/3,' (1/3)')):
                if abs(P/(r.period_d*f)-1)<0.004:
                    ph=((T0-r.t0_bkjd+r.period_d/2)%r.period_d)-r.period_d/2
                    if abs(ph)<0.15 or f<1: m=f'#{r.no}{nm}'
        out.append(dict(rank=it+1,P=P,T0=T0n,dh=dh,z=z,depth=d,err=s['err'],sig=d/s['err'],n=n,npos=int((dd>0).sum()),anti=b['anti'],wo=w,sffd=float(a[0][0]),sffz=float(a[0][0]/a[1][0]),sffs=float(a[0][0]/sf['err']),match=m)); o=out[-1]
        print(f"{e} no.{it+1}: P {P:.5f} T0 {T0n:.3f} length {dh} h depth {f0(d)}+-{f0(s['err'])} ({o['sig']:.1f}s, z {z:.1f}, n {o['npos']}/{n}, without best {f0(w[0])}+-{f0(w[1])}); K2SFF {f0(o['sffd'])} (z {o['sffz']:.1f}, {o['sffs']:.1f}s); strongest brightening {b['anti']:.1f} -> {m}",flush=True)
        cut=cut+[(P,T0,dh/24)]
        if z<6.8: break
    json.dump(out,open(f'{B}out/blind_{e}.json','w'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
