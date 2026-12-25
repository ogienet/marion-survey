"""refine the strong unlisted clocks found on listed stars, cut them out, retest the listed lines (own best-weight curve and K2SFF)"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib, pickle
X0={247335183:(8.3926,2990.592),210495066:(3.7428,2230.461),247444723:(1.6305,2987.751),248853129:(15.5453,3081.639),203975038:(29.2136,2087.487),246402240:(3.0414,2905.764),201659208:(27.1179,2754.273),251533018:(13.5168,3352.983),246511344:(13.708,2907.358)}
def go(e):
    with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,keep=False,nn=60)
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; W=ret[int(rows[0].no)][1]
    P0,Tz=X0[e]; T=W[-1].t[-1]-W[0].t[0]; best=(0,)
    for dh in (0.5,0.8,1.2,1.7,2.3,3.2):
        L=lcset(W,dh/24,sigs); F=lcset(S,dh/24,sigs); dP=P0*(dh/24/6)/T; Ps=np.arange(P0*0.9985,P0*1.0015,max(dP,2e-6)) if T<200 else np.arange(P0*0.9998,P0*1.0002,max(dP,2e-6)); off=np.arange(-0.06,0.0601,0.005)
        for P in Ps:
            d,er,n=clock_fast(L,P,Tz+off); z=np.nan_to_num(d/er); j=np.argmax(z)
            if z[j]>best[0]: best=(z[j],P,Tz+off[j],dh)
    z,P2,T2,dh=best; L=lcset(W,dh/24,sigs); F=lcset(S,dh/24,sigs); a=stats(L,P2,T2,dh/24,200); b=stats(F,P2,T2,dh/24,200); ev=dips(L,P2,T2+a['off'],a['rand_std']); ef=dips(F,P2,T2+a['off'],b['rand_std'])
    print(f"== {e} unlisted clock: P {P2:.5f} T0 {T2+a['off']:.3f} length {dh} h: own {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s) n {a['ndips']} deepest other {f0(a['deepest_other'])}; K2SFF {f0(b['depth'])}+-{f0(b['err'])} ({b['sig']:.1f}s) | single dips own "+' '.join(f"{t:.2f}:{f0(x)}+-{f0(s)}" for _,k,t,x,s,f in ev[:14])+' | K2SFF '+' '.join(f"{f0(x)}" for _,k,t,x,s,f in ef[:14]))
    ex=(P2,T2+a['off'],dh/24)
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]; Wi=ret[int(r.no)][1]
        for lab,mask in (('without cut',oth),('unlisted clock cut out',oth+[ex])):
            L=lcset(Wi,dur,mask) if mask else lcset(Wi,dur); F=lcset(S,dur,mask) if mask else lcset(S,dur); a=stats(L,P,T0,dur,300); b=stats(F,P,T0,dur,300); g=grp(dips(L,P,T0+a['off'],a['rand_std']))
            print(f"   #{r.no} P={P} {lab}: own n {a['ndips']} {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s zcal {a['zcalr']:.1f}) deepest other {f0(a['deepest_other'])} rank {a['rankd']}/{a['n_other']} pos {g['npos']}/{g['n']} oe {g['oe']:.1f} | K2SFF {f0(b['depth'])}+-{f0(b['err'])} ({b['sig']:.1f}s)",flush=True)
    return [float(x) for x in ex]
if __name__=='__main__':
    R={}
    for e in [int(x) for x in sys.argv[1:]]:
        try: R[str(e)]=go(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
    json.dump(R,open(f'{B}out/unl_{sys.argv[1]}.json','w'))
