"""refine the strong UNLISTED clocks found by the blind search of the PLD curves (listed clocks cut out) and write them to extra.json so that every program can cut them out"""
import run_sig as rs
from run_sig import *
import pld, pickle
X={201855371:(17.9670,1984.954),206135682:(20.1939,2155.542),212065078:(3.6491,2308.771),212343667:(7.6040,2391.131),201390048:(12.7209,2751.961),248604454:(4.1403,3075.309)}
EXo={}
for e,(P0,Tz) in X.items():
    Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; cs=camps(rows[0]); S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in cs]; T=max(q.t[-1] for q in Q)-min(q.t[0] for q in Q); best=(0,)
    for dh in (0.8,1.2,1.7,2.3,3.0,4.0,5.0):
        L=pld.pset(Q,dh/24,sigs); 
        for P in P0*(1+np.linspace(-1,1,161)*min(0.004,0.08*P0/T)): 
            off=np.arange(-.12,.1201,.005); d,u,n=clock_fast(L,P,Tz+off); z=np.nan_to_num(d/u,nan=-9); j=int(np.argmax(z))
            if z[j]>best[0]: best=(float(z[j]),float(P),float(Tz+off[j]),dh,float(d[j]),int(n[j]))
    z,P,T0,dh,d,n=best; F=lcset(S,dh/24,sigs); a=clock_fast(F,P,T0); L=pld.pset(Q,dh/24,sigs); s=stats(L,P,T0,dh/24,300); EXo[str(e)]=[P,T0,dh/24]
    span=np.arange(np.ceil((min(q.t[0] for q in Q)-T0)/P),np.floor((max(q.t[-1] for q in Q)-T0)/P)+1); tk=T0+span*P; lines='; '.join(f"#{r.no} P={r.period_d}: ratio {r.period_d/P:.4f}, closest approach of dips {min(abs(((t-r.t0_bkjd+r.period_d/2)%r.period_d)-r.period_d/2) for t in tk if any(q.t[0]<=t<=q.t[-1] for q in Q))*24:.1f} h" for r in rows)
    print(f"{e}: unlisted clock P {P:.4f} T0 {T0:.3f} length {dh} h depth {f0(d)}+-{f0(s['err'])} ({d/s['err']:.1f}s, n {n}), K2SFF {f0(a[0][0])} (z {a[0][0]/a[1][0]:.1f}) | {lines}",flush=True)
json.dump(EXo,open(B+'out/extra.json','w'))
