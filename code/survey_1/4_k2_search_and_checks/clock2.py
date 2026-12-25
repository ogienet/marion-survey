# the same test as clock.py for the later rounds: take period, time, length and campaigns from vet_auto2.csv, fold every other red dwarf of those campaigns on that clock
import sys,os,numpy as np,pandas as pd; B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path.insert(0,B+'code'); sys.path.insert(0,B+'pkg'); import clock as C
V=pd.read_csv(B+'out/vet_auto2.csv'); S=pd.read_parquet(B+'data/sample_k2.parquet').drop_duplicates('epic').set_index('epic'); L=[l.split() for l in open(B+'data/groups.txt') if l.strip()]
for _,e,P in L:
    e=int(e); P=float(P); q=V[(V.epic==e)&((V.P/P-1).abs()<2e-3)].iloc[-1]; camps=[int(c) for c in str(q.camps).split('/')]; o=C.fold_all(float(q.P),float(q['T0']),float(q.dur_h)/24,camps,e)
    if not len(o): print(e,'no light curves for campaigns',camps,flush=True); continue
    g=o.groupby('epic').agg(S1=('S1',lambda v:float(np.sign((np.sign(v)*v**2).sum())*np.sqrt(abs((np.sign(v)*v**2).sum())))),Sh=('Sh','max'),S2=('S2','max')); me=g.S1.get(e,np.nan); z=g.drop(index=[e],errors='ignore'); w=1.4826*np.median(np.abs(z.S1-np.median(z.S1))); hi=z[z.S1>max(5,4.5*w)]
    print(f"{e} P {q.P:.5f} C{q.camps}: {len(z)} other red dwarfs; this star {me:.1f}; the others: middle {np.median(z.S1):.2f}, width {w:.2f}, above 5: {len(hi)} {[(int(k),round(v,1)) for k,v in hi.S1.sort_values(ascending=False).head(4).items()]}",flush=True)
