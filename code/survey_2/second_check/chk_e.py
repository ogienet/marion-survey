import run_sig as rs, pld, pickle
from run_sig import *
EXc={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+'out/extra.json')).items()}
def L3(e,cs,dur,cut):
    Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,CH[str(e)][str(c)]) for c in cs]; S=[sff_campaign(e,c,CH[str(e)][str(c)]) for c in cs]; return dict(PLD=pld.pset(Q,dur,cut or None),roll=lcset(own,dur,cut or None),K2SFF=lcset(S,dur,cut or None))
if '634' in sys.argv[1:]:
    for no in (634,638,603,630):
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); sig=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e]; j=[x.no for x in LIST.itertuples() if x.epic==e].index(no); cut=others(sig,j,EXc.get(e,[])); P,T0=r.period_d,r.t0_bkjd
        for dh in (0.5,1.0):
            for nm,L in L3(e,camps(r),dh/24,cut).items():
                N=nullscan(L,P,T0,dh/24); er=float(np.nanstd(N['d0'])); a=clock_fast(L,2*P,T0); b=clock_fast(L,2*P,T0+P); w=er/N['claim'][1]; print(f"#{no} {nm} {dh} h box: set A {f0(a[0][0])}+-{f0(a[1][0]*w)} set B {f0(b[0][0])}+-{f0(b[1][0]*w)} difference {abs(a[0][0]-b[0][0])/np.hypot(a[1][0],b[1][0])/w:.1f}s",flush=True)
if '616' in sys.argv[1:]:
    for no,stars in ((616,(246270904,246001913,246124330,245953702,246414707)),(609,(220637432,220291582,220592745,220290988))):
        r=[x for x in LIST.itertuples() if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; s=[]
        for k in stars:
            Q=pickle.load(open(f'{B}out/Q_{k}.pkl','rb')); ot=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==k and x.no!=no]+EXc.get(k,[]); L=pld.pset(Q,dur,ot or None); N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); s.append(f"{k}{'*' if k==r.epic else ''}: {f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:+.1f}s)")
        print(f"#{no} P={P} ({P/THRP:.3f} thruster cycles) on stars of the same campaign (* its own): "+' | '.join(s),flush=True)
if '618' in sys.argv[1:]:
    e=211611158; cut=[(14.77745,2306.115,2/24),(10.61625,2311.740,2.6/24)]; L=L3(e,(5,16,18),4.0/24,cut); P,T0=26.35657,2326.165
    for nm,l in L.items(): print(nm,'dips at 26.357 d: '+' '.join(f"{x[2]:.2f}:{f0(x[3])}+-{f0(x[4]*1.2)}" for x in clock(l,P,T0)[2]),flush=True)
    l=L['PLD']; ev=[]
    for o in l:
        z=-o.N/np.sqrt(np.maximum(o.D,1e-9))/o.seff; z[o.D<0.5*o.full]=0; used=np.zeros(len(z),bool)
        for _ in range(5):
            i=int(np.argmax(np.where(used,-9,z))); ev.append((o.tc[i],z[i],-o.N[i]/o.D[i])); used|=np.abs(o.tc-o.tc[i])<0.4
    print('strongest single 4 h dips (time z ppm): '+' '.join(f"{t:.2f}:{z:.1f}:{f0(d)}" for t,z,d in sorted(ev)))
    for m in (1,2,3):
        for k in range(m):
            for nm in ('PLD','K2SFF'): d,u,n=clock_fast(L[nm],P*m,T0+k*P); print(f"   {nm} P x{m} phase {k}: {f0(d[0])} (z {d[0]/u[0]:.1f}, n {n[0]})",end='')
    print()
