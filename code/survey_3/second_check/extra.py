"""stars with a strong UNLISTED dip clock found by the full search: refine it, cut it out, retest the listed lines"""
import run_sig as rs
from run_sig import *
import pickle
X0={247094147:(5.6126,2992.217),206215704:(2.2554,2145.434),211314705:(3.7927,2311.021),211718187:(5.5165,2308.714),247455141:(3.0745,2989.961),248780202:(3.0482,3074.907)}
def main(es):
    EX=json.load(open(B+'out/extra.json')) if os.path.exists(B+'out/extra.json') else {}
    for e in es:
        rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
        own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; P0,Tz=X0[e]; T=own[-1].t[-1]-own[0].t[0]; best=(0,)
        for dh in (0.6,0.9,1.3,1.8,2.4):
            L=lcset(own,dh/24,sigs); F=lcset(S,dh/24,sigs); dP=P0*(dh/24/6)/T; Ps=np.arange(P0*0.9985,P0*1.0015,max(dP,2e-6)); off=np.arange(-0.05,0.0501,0.005)
            for P in Ps:
                d,er,n=clock_fast(L,P,Tz+off); d2,er2,n2=clock_fast(F,P,Tz+off); z=np.nan_to_num(d/er)+0.6*np.nan_to_num(d2/er2); j=np.argmax(z)
                if z[j]>best[0]: best=(z[j],P,Tz+off[j],dh,d[j],d[j]/er[j],n[j],d2[j],d2[j]/er2[j])
        _,P2,T2,dh,d,z,n,ds,zs=best; EX[str(e)]=[float(P2),float(T2),float(dh/24)]; json.dump(EX,open(B+'out/extra.json','w'))
        L=lcset(own,dh/24,sigs); F=lcset(S,dh/24,sigs); a=stats(L,P2,T2,dh/24,300); b=stats(F,P2,T2,dh/24,300)
        print(f"== {e}: UNLISTED clock P {P2:.5f} T0 {T2:.3f} dur {dh} h: own {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s, n {a['ndips']}, deepest other {f0(a['deepest_other'])}) sff {f0(b['depth'])}+-{f0(b['err'])} ({b['sig']:.1f}s)")
        ex=(P2,T2,dh/24)
        for i,r in enumerate(rows):
            P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]; mask=oth+[ex]
            L=lcset(own,dur,mask); F=lcset(S,dur,mask); a=stats(L,P,T0,dur,600); b=stats(F,P,T0,dur,600); ev=dips(L,P,T0+a['off'],a['rand_std']); g=grp(ev)
            k=np.arange(0,int((own[-1].t[-1]-T0)/P)+1); t=T0+k*P; t=t[[any(q.t[0]<=x<=q.t[-1] for q in own) for x in t]]; sep=((t-T2+P2/2)%P2-P2/2)*24; hit=np.abs(sep)<(dur+dh/24)*12
            print(f"  #{r.no} P={P} with every other clock cut out: own n {a['ndips']} {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s; zcal {a['zcal']:.1f}; deepest other {f0(a['deepest_other'])}, rank {a['rankd']}/{a['n_other']}, random >= {a['rand_ge']}/600) | sff {f0(b['depth'])}+-{f0(b['err'])} ({b['sig']:.1f}s; zcal {b['zcal']:.1f}; rank {b['rankd']}) | camp "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in g['camp'].items())+f" | odd/even {g['oe']:.1f}s | ratio {P/P2:.4f}; {hit.sum()} of {len(t)} dips fall on dips of the unlisted clock",flush=True)
            pickle.dump(dict(own={k:a[k] for k in a if k!='N'},sff={k:b[k] for k in b if k!='N'},ev=ev,g=g),open(f"{B}out/clean{r.no:02d}.pkl",'wb'))
if __name__=='__main__': main([int(x) for x in sys.argv[1:]] or list(X0))
