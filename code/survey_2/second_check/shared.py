"""is a claimed clock an instrument effect?  depth at the claimed clock on every OTHER star of the same campaign that I have pixels for (my list and the earlier checker's list), in units of that star's own scatter at other clocks"""
import run_sig as rs
from run_sig import *
import glob, pickle
OLD='/home/claude/skeptic/k2/'; CHO=json.load(open(OLD+'out/choice.json'))
def tpf_from(base,e,c):
    import lib, analyse
    b0=lib.B; lib.B=base
    try: o=lib.load_tpf(e,c)
    finally: lib.B=b0
    roll_pos(o); return o
want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.no]
need={}
for r in LIST.itertuples():
    if r.no in want:
        for c in camps(r): need.setdefault(c,[]).append(r)
res={}
for c in sorted(need):
    stars=[(B,int(k),v[str(c)]) for k,v in CH.items() if str(c) in v]+[(OLD,int(k),v[str(c)]) for k,v in CHO.items() if str(c) in v]
    Q=[]
    for base,e,ch in stars:
        if any(e==x[0] for x in Q): continue
        try: o=tpf_from(base,e,c); q=own_campaign(e,c,ch,o=o); Q.append((e,q))
        except Exception as ex: print('skip',e,c,type(ex).__name__,ex)
    for r in need[c]:
        P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; Z=[]; own=None
        for e,q in Q:
            L=[mk(q.t,q.y,q.A,q.good,dur,f'c{c}')]; N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; z=N['claim'][0]/np.std(d0)
            if e==int(r.epic): own=z
            else: Z.append((e,round(float(z),1)))
        z=np.array([a[1] for a in Z]); res.setdefault(int(r.no),[]).append((c,own,Z))
        print(f"#{r.no} {r.epic} C{c} P={P}: own star {own:+.1f}s | same clock on {len(Z)} other stars: mean {z.mean():+.2f} rms {z.std():.2f} (sum/sqrt n {z.sum()/np.sqrt(len(z)):+.1f}) | "+' '.join(f'{a}:{b:+.1f}' for a,b in Z),flush=True)
pickle.dump(res,open(f"{B}out/shared_{want[0]}.pkl",'wb'))
