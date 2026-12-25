"""collect all numbers of every line in one table (for writing the reasons)"""
from vl import *
F2=pickle.load(open(B+'out/fap2.pkl','rb')); CM=pickle.load(open(B+'out/cm.pkl','rb'))
def g(no): return pickle.load(open(f'{B}out/ev{no}.pkl','rb'))
def sgn(q): return 'none' if not q else f"{f0(q['d'])}+-{f0(q['err'])} ({q['sig']:.1f}s, {q['npos']}/{q['n']})"
if __name__=='__main__':
    for r in LIST.itertuples():
        no=int(r.no); R=g(no); c=pickle.load(open(f'{B}out/cen{no}.pkl','rb')); a=pickle.load(open(f'{B}out/avg{no}.pkl','rb')); w=pickle.load(open(f'{B}out/wpix{no}.pkl','rb')); q=R['PLD']
        print(f"#{no} {r.epic} C{'/'.join(map(str,R['cs']))} P {r.period_d} -> {R['P']:.4f}, T0 {R['T']:.3f}, dur {r.dur_h}, best {R['T_PLD']:.1f}/{R['T_K2SFF']:.1f} h")
        print('   '+' | '.join(f"{n} {sgn(R.get(n))}" for n in NAMES)+f" | pixel-weighted {f0(w['d'])}+-{f0(w['err'])} ({w['d']/w['err']:.1f}s) | mean of 4 {a['sig']:.1f}s")
        print(f"   listed clock unshifted: PLD {f0(q['d0'])} ({q['d0']/q['err']:.1f}s) ROLL {f0(R['ROLL']['d0'])} ({R['ROLL']['d0']/R['ROLL']['err']:.1f}s); wrong clocks {q['nge']}/{q['nn']} best {q['znull']:.1f}; odd/even {q['oe']:.1f}; half {f0(q['half'][0])}+-{f0(q['half'][1])} n{q['half'][2]} = {q['half'][0]/q['half'][1] if q['half'][2] else np.nan:.1f}s; without best {f0(q['wo'][0])}+-{f0(q['wo'][1])}")
        print('   per campaign PLD '+' '.join(f"C{k}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for k,v in q['camp'].items())+' K2SFF '+(' '.join(f"C{k}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for k,v in R['K2SFF']['camp'].items()) if R.get('K2SFF') else ''))
        print('   place: '+f"loss {f0(c['a0'])}+-{f0(c['ea'])} ({c['a0']/c['ea']:.1f}s) offset {c['R']:.1f}+-{c['eR']:.1f} p {c['pR']:.2f} sat {c['sat']} | neighbours "+' '.join(f"[{h['sep']:.1f} dm{h['dm']:+.1f} dchi {h['dchi']:+.1f} p_nb {h['p_nb']:.3f} need {h['need']*100:.2f}%]" for h in c['H']))
        if 'frac' in R:
            s=[]
            for m,z in R['frac'].items():
                x=z['PLD']; v=wm([k[2] for k in x],[k[3] for k in x]); n=sum(np.isfinite(k[2]) for k in x); s.append(f"P/{m} {(q['d']-v[0])/np.hypot(v[1],q['err']):.1f}s(n{n})")
            print('   shorter periods missing by: '+' '.join(s))
        f=[(k[1],v) for k,v in F2.items() if k[0]==no]; print('   noise search: '+' '.join(f"{n}: listed {z:.1f} noise {mx.mean():.1f}+-{mx.std():.1f} max {mx.max():.1f} {int((mx>=z).sum())}/{len(mx)}" for n,(z,mx) in f)+' | firings inside '+' '.join(str(t[2]) for t in R['thr'])+' | points inside '+' '.join(f'{t[3]:.2f}' for t in R['thr'][:8]))
