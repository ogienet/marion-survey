"""206119924: how the depths depend on the aperture; circles against masks that follow the bleed columns (code 100+r)"""
import run_sig as rs, pld, pickle
from run_sig import *
from lib import aperture,satcols
e=206119924; c=3; ch=dict(CH[str(e)][str(c)]); o=load_tpf(e,c); np.set_printoptions(linewidth=250,suppress=True)
print('mean image (1000 e/s):'); print(np.round(np.where(o.val,o.img,0)/1e3).astype(int)); print('saturated columns',satcols(o),'centre',np.round(ch['cen'],2))
F0=None
for r in (2.6,3.2,4.0,5.0,102.6,103.2,104.0):
    fr=aperture(o,*ch['cen'],r); s=f"r {r:5.1f}: {fr.sum():.1f} px, light {np.nansum(np.where(o.val,o.img,0)*fr)/1e3:.0f}k of {np.nansum(np.where(o.val,o.img,0))/1e3:.0f}k e/s;"
    h=dict(ch,r=r); own=[own_campaign(e,c,h)]; sg=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST[LIST.epic==e].itertuples()]; q=pld.campaign(e,c,sg,float(np.median([a[2] for a in sg])),dict(h,prots=[])); qs=[q]
    for no in (643,644,646,642):
        x=[y for y in LIST.itertuples() if y.no==no][0]; P,T0,dur=x.period_d,x.t0_bkjd,x.dur_h/24; w=[]
        for L in (pld.pset(qs,dur,CUT[no]),lcset(own,dur,CUT[no])): N=nullscan(L,P,T0,dur); er=float(np.nanstd(N['d0'])); w.append(f"{f0(N['claim'][0])}+-{f0(er)} ({N['claim'][0]/er:.1f}s)")
        s+=f" | {no}: pixel-share {w[0]}, roll {w[1]}"
    print(s,flush=True)
