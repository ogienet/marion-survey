"""list B: the same measurement (1) at the same phase of the thruster cycle: every dip time moved by whole cycles (up to 30 either way), (2) in the 3 d around the dip only; how high does noise go there?"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; ts=TIMES[no]; tc=[b[2] for b in R['dips']]; C,Q,own=curves(e,c,ts=ts); cut=CB.get(no,[]); s=f"#{no} {H} h, spacing {(tc[-1]-tc[0])/(len(tc)-1)/THRP:.2f} thruster cycles:"
    for nm in ('PLD','roll','K2SFF'):
        l=C[nm](H,cut); z,sg,ok=strength(l,ts)
        for i,t in enumerate(tc):
            v=[]
            for k in range(-30,31):
                if abs(k)*THRP<H/24+.05: continue
                x=t+k*THRP
                if any(abs(x-y)<H/24+.05 for y in tc): continue
                j=int(round((x-l.tc[0])/l.step))
                if 0<=j<len(z) and np.isfinite(z[j]): v.append(z[j])
            m=(np.abs(l.tc-t)<1.5)&np.all([np.abs(l.tc-y)>H/24+.05 for y in tc],0)&np.isfinite(z); w=z[m]; j=int(round((t-l.tc[0])/l.step)); a=z[j] if 0<=j<len(z) else np.nan
            s+=f" {nm} dip {i+1} {a:.1f}: same phase rms {np.std(v):.2f} highest {max(v):.1f} lowest {min(v):.1f} (n {len(v)}), nearby rms {np.std(w):.2f} highest {w.max():.1f};" if len(v) and len(w) else f" {nm} dip {i+1}: no data;"
    print(s,flush=True)
