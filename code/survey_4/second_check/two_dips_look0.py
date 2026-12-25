from base import *
for l in LINES:
    s=f'{l.id} {l.e} dur {l.dur*24:.1f}h |'
    for c in l.camps:
        o=load(l.e,c); g=o.ok; t=o.t[g]; y0,x0=np.unravel_index(np.argmax(o.im0),o.im0.shape); mx=np.nanmax(np.where(np.isfinite(o.f[g]),o.f[g],0),0).max()
        dd=[x for x in l.tt if t[0]-1<x<t[-1]+1]
        s+=f' c{c}: Kp {o.kp:.2f} ch{o.ch} stamp {o.img.shape} npix {o.val.sum()} maxpix {mx:.2e} t {t[0]:.1f}-{t[-1]:.1f} n{g.sum()} dips '
        for x in dd:
            w=np.abs(o.t-x)<l.dur/2; ins=(g&w).sum(); all_=np.nansum(np.abs(np.where(np.isfinite(o.t),o.t,-9)-x)<l.dur/2)
            b=((t>x-l.dur/2-.3)&(t<x-l.dur/2)).sum()/(.3/CAD); a=((t<x+l.dur/2+.3)&(t>x+l.dur/2)).sum()/(.3/CAD)
            fl=o.q[np.isfinite(o.t)&w]; s+=f'[{x}: {ins}/{l.dur/CAD:.0f} bef {b:.2f} aft {a:.2f} thr {((fl&THR)>0).sum()} rb {((fl&ROLLB)>0).sum()} edge {x-t[0]:.1f}/{t[-1]-x:.1f}]'
        s+=' |'
    print(s,flush=True)
