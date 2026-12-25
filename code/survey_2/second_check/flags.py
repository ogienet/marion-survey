"""do the claimed dips fall on flagged spacecraft events (wheel desaturation = 32, thruster firing = 1048576/524288)?  Uses every cadence, flagged or not."""
import run_sig as rs
from run_sig import *
for r in LIST.itertuples():
    P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24
    for c in camps(r):
        o=load_tpf(int(r.epic),c); t=o.t.copy(); n=np.arange(len(t)); g=np.isfinite(t); t=np.interp(n,n[g],t[g]) if g.sum()<len(t) else t
        k,tk=events(P,T0,t[0],t[-1]); s=''
        for nm,bit in (('desat',32),('thruster',1048576),('possible thruster',524288)):
            m=(o.q&bit)>0
            if not m.any(): s+=f' {nm}: none flagged;'; continue
            tb=np.sort(t[m]); tb=tb[np.r_[True,np.diff(tb)>0.05]]; near=lambda x:np.min(np.abs(x[:,None]-tb[None,:]),1)<dur/2+CAD
            f=near(tk).mean(); rnd=np.mean([near(events(P,T0+x,t[0],t[-1])[1]).mean() for x in np.linspace(0.05,0.95,60)*P]); dt=np.median(np.diff(tb)) if len(tb)>2 else np.nan
            s+=f' {nm}: {len(tb)} events, typical step {dt:.3f} d, share of claimed dips near one {f:.2f} (other clocks {rnd:.2f});'
        print(f'#{r.no} {r.epic} C{c} P={P} n {len(tk)}:'+s,flush=True)
