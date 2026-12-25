"""K2SFF photometry (their aperture, their raw flux) with my joint trend+rotation+roll model instead of their correction"""
import sys, pickle, run_sig as rs
from run_sig import *
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def go(no):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e]+EX.get(e,[]); oth=[s for s in sigs if s[0]!=P]; Q=[]; use=[]
    for c in cs:
        o=load_tpf(e,c); roll_pos(o); best=None
        for ext in (1,2,4,6,12,14,16,18,20):
            h=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits')[ext].data; g=(h['MOVING']==0)&np.isfinite(h['FRAW'])&np.isfinite(h['T']); t=np.array(h['T'][g],float); y=np.array(h['FRAW'][g],float); cad=np.array(h['CADENCENO'][g],int); s=np.interp(cad,o.cad[o.g0],o.s[o.g0]); b=np.interp(cad,o.cad[o.g0],o.b[o.g0]); q=Camp(); q.c=c; q.t=t; q.y=y/np.median(y)-1; q.A=design(t,ch[str(c)]['dt'],s,b,ch[str(c)]['win'],ch[str(c)]['deg'],ch[str(c)]['prots']); q.good,q.sg,_=robust_fit(q.y,q.A); L=mk(t,q.y,q.A,q.good,dur,'x'); m=(L.D>.6*L.full)&~in_dips(L.tc,sigs,.05); d=-(L.N/np.maximum(L.D,1e-9))[m]; sc=1.4826*np.median(np.abs(d-np.median(d)))
            if best is None or sc<best[0]: best=(sc,ext,q)
        Q.append(best[2]); use.append((c,best[1],round(best[0]*1e6)))
    L=lcset(Q,dur,oth) if oth else lcset(Q,dur); s=stats(L,P,T0,dur,600); g=grp(dips(L,P,T0+s['off'],s['rand_std'])); print(f"#{no} {e}: K2SFF raw flux + my roll/rotation model: {f0(s['depth'])}+-{f0(s['err'])} ({s['sig']:.1f}s, zcal {s['zcal']:.1f}) n {s['ndips']} deepest other {f0(s['deepest_other'])} rank {s['rankd']}/{s['n_other']} random>= {s['rand_ge']}/600 | "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in g['camp'].items())+f" positive {g['npos']}/{g['n']} | apertures {use}",flush=True); pickle.dump({k:s[k] for k in s if k!='N'},open(f"{B}out/sffraw{no:02d}.pkl",'wb'))
for n in sys.argv[1:]:
    try: go(int(n))
    except Exception as ex:
        import traceback; traceback.print_exc()
