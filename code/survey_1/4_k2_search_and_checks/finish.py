# for every star that stands: light-curve table, list of dips, fits (own photometry and EVEREST), plots, summary line
import sys,os,json,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2c/code'); sys.path.insert(0,'/home/claude/marion/k2c/pkg'); import vetall as VA,top,fit2,kopp; W=VA.W; VF_PROT={210754620:.6334}
def go(e,Q,only=None,extra=()):
    T,R=VA.signals(e,Q); T=[s for s in T if only is None or any(abs(s['P']/p-1)<3e-3 for p in only)]+[dict(P=p[0],T0=p[1],dur=p[2],depth=p[3],score=0,camps=list(p[4]),S=0) for p in extra]; R=[r for r in R if all(abs(r['P']/s['P']-1)>2e-3 for s in T)]; R=[r for r in R if not(e in VF_PROT and abs(r['P']/VF_PROT[e]-1)<.02)]; have={int(f.split('_')[1][:-4]) for f in os.listdir(VA.V.O) if f.startswith(f'{e}_')}
    sig=[s for s in T+R if s['depth']==s['depth']]
    for s in sig: s['camps']=[c for c in s['camps'] if c in have]
    x=VA.S.loc[e]; st=dict(R=float(x.R),M=float(x.M),T=float(np.nanmean([x.Teff,x.teff])) if 'teff' in x and np.isfinite(x.teff) and abs(x.teff-x.Teff)<350 else float(x.Teff),eR=float(x.R)*.032,eM=float(x.M)*.03)
    tab,summ,*_=top.record(e,sig,verbose=False); json.dump(dict(epic=e,star=st,signals=sig,summary=summ),open(W+f'out/top/{e}_info.json','w'),default=float); out=[]
    for k,s in enumerate(sig):
        q=tab[(np.abs(tab.P/s['P']-1)<1e-4)&(tab.n_pts>0)]; pos=int((q.own_ppm>0).sum()); u=summ[k]; L=f"{e} P {s['P']:.5f}{'' if k<len(T) else ' (other signal of the star)'}: {pos} of {len(q)} dips positive; own {u['depth_own']:.0f}+-{u['err_own']:.0f}, EVEREST {u['depth_ev']:.0f}+-{u['err_ev']:.0f}; odd/even {u['oe_own']:.1f} own {u['oe_EVEREST']:.1f} EVEREST; half phase {u['sec_own']:.1f} / {u['sec_EVEREST']:.1f}; timing "+' '.join(f"C{c} {u[f'oc_C{c}']:+.0f} min" for c in s['camps'] if f'oc_C{c}' in u); print(L,flush=True)
        for src in('own','everest'):
            fn=W+f'out/top/{e}_{k+1}_{src}_fit.json'
            try: v,C=fit2.run(e,k,sig,st,src); json.dump(v,open(fn,'w')); np.save(fn[:-5]+'.npy',C.astype('f4'))
            except Exception as z: print('   fit',src,type(z).__name__,z,flush=True); continue
            g=lambda q,d:f"{q[0]:.{d}f} (-{q[0]-q[1]:.{d}f} +{q[2]-q[0]:.{d}f})"; Sx,ax,Lx=kopp.insol(v['P'][0],st['R'],st['M'],st['T']); print(f"   {src}: P {g(v['P'],5)} T0 {g(v['T0_bjd'],4)} k {g(v['k'],4)} b {g(v['b'],2)} T14 {g(v['T14_h'],2)} h Rp {g(v['Rp'],2)} [95% {v['Rp95'][0]:.2f}-{v['Rp95'][1]:.2f}] grazing {v['graz']*100:.0f}% P(<1.8) {v['p18']*100:.0f}%; a {ax:.4f} AU, S {Sx:.2f} ({kopp.zone(Sx,st['T'])}); star R {st['R']:.3f} M {st['M']:.3f} T {st['T']:.0f} d {x.dist:.1f} pc",flush=True)
    try:
        import nbtab; N=nbtab.table(e,sig[:len(T)]); N.to_csv(W+f'out/top/{e}_neighbours.csv',index=False); print('   neighbours within 25 arcsec: '+('none' if not len(N) else '; '.join(f"{r.sep} as dG {r.dG:+.1f} share {r.share_in_aperture} needs {r.need_real} ({r.dr4_points} DR4 points, {r.in_dip} in dip, {r.low_points} low)" for r in N.drop_duplicates('neighbour').itertuples())),flush=True)
    except Exception as z: print('   neighbours',type(z).__name__,z,flush=True)
    try:
        import dipplot
        for k,s in enumerate(sig): dipplot.fig(e,k,sig,f"{s['P']:.2f}d")
        dipplot.folded(e,sig,[f'signal {i+1}' for i in range(len(sig))])
    except Exception as z: print('   plots',type(z).__name__,z,flush=True)
if __name__=='__main__':
    Q=VA.load(W+'out/all.pkl')
    for a in sys.argv[1:]:
        e=int(a.split(':')[0]); only=[float(p) for p in a.split(':')[1].split(',')] if ':' in a else None
        try: go(e,Q,only)
        except Exception as z: print(e,type(z).__name__,z,flush=True)
    print('FINDONE',flush=True)
