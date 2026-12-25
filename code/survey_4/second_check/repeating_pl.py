"""pictures: every dip of a line in four curves (dips masked while trend and correction are trained), the uncorrected light below, thruster firings as ticks; plus the fold"""
from vl import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def binned(t,y,w):
    b=np.floor((t)/w).astype(int); u=np.unique(b); return np.array([t[b==k].mean() for k in u]),np.array([np.median(y[b==k]) if (b==k).sum()<3 else y[b==k].mean() for k in u])
def go(r,S):
    e=int(r.epic); R=pickle.load(open(f'{B}out/ev{r.no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; cut=R['cut']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; ev=[a for a in R['PLD']['ev']]; tot=len(ev)
    if len(ev)>8: ev=[a for a in ev if np.isfinite(a[3])][:8]
    W=max(0.9,3.2*dur); n=len(ev); fig,ax=plt.subplots(3,max(n,4),figsize=(3.1*max(n,4),10.5),gridspec_kw=dict(height_ratios=[3.2,1.0,1.4]),squeeze=False)
    dep=R['PLD']['d']; O={(nm,c):S.prep(nm,c,cut,sigs) for nm in NAMES for c in S.cs}; sg=np.median([O['PLD',c].sg for c in S.cs]); step=max(7*sg,1.6*abs(dep))
    for i,(c,k,t,x,u,f) in enumerate(ev):
        a=ax[0,i]
        for m,nm in enumerate(NAMES):
            o=O[nm,c]
            if o is None: continue
            q=o.q; w=np.abs(q.t-t)<W; g=o.g; h=(q.t-t)*24; a.plot(h[w&g],o.clean[w&g]*1e6-m*step*1e6,'.',c='0.65',ms=2.5); a.plot(h[w&~g],np.clip(o.clean[w&~g]*1e6,-.45*step*1e6,.45*step*1e6)-m*step*1e6,'x',c='salmon',ms=3)
            if (w&g).sum()>3: bt,by=binned(q.t[w&g]-t+50,o.clean[w&g],max(dur/3,.045)); a.plot((bt-50)*24,by*1e6-m*step*1e6,'-o',c=f'C{m}',ms=3.5,lw=1)
            a.axhline(-m*step*1e6,c='k',lw=.4)
        th=S.CV[c]['meta']['thr']; th=th[np.abs(th-t)<W]; a.plot((th-t)*24,np.full(len(th),.62*step*1e6),'b|',ms=7); a.axvspan(-dur*12,dur*12,color='gold',alpha=.25); a.set_ylim(-3.7*step*1e6,.72*step*1e6); a.set_xlim(-W*24,W*24)
        a.set_title(f"C{c} {t:.2f} {f0(x)}+-{f0(u*R['PLD']['infl'])}",fontsize=9)
        a=ax[1,i]; q=S.CV[c]['ROLL']; w=np.abs(q.t-t)<W; a.plot((q.t[w]-t)*24,(q.y[w]-np.median(q.y[w]))*1e6 if w.any() else [], 'k.',ms=2.5); a.axvspan(-dur*12,dur*12,color='gold',alpha=.25); a.set_xlim(-W*24,W*24)
        if i==0: ax[0,0].set_ylabel('PLD / ROLL / K2SFF / EVEREST (ppm, offset)'); a.set_ylabel('uncorrected')
    for i in range(n,max(n,4)): ax[0,i].axis('off'); ax[1,i].axis('off')
    for m,nm in enumerate(NAMES[:4]):
        a=ax[2,m]; PH=[];Y=[]
        for c in S.cs:
            o=O[nm,c]
            if o is None: continue
            ph=(o.q.t-T0+P/2)%P-P/2; w=(np.abs(ph)<max(5*dur,.35))&o.g; PH.append(ph[w]);Y.append(o.clean[w])
        PH=np.concatenate(PH);Y=np.concatenate(Y); a.plot(PH*24,Y*1e6,'.',c='.7',ms=2); bt,by=binned(PH+50,Y,max(dur/4,.03)); a.plot((bt-50)*24,by*1e6,'-o',c=f'C{m}',ms=4); a.axvspan(-dur*12,dur*12,color='gold',alpha=.25); a.axhline(0,c='k',lw=.5); l=max(4.0*np.std(by),1.6*abs(dep),2*sg); a.set_ylim(-l*1e6,l*1e6); q=R.get(nm); a.set_title(f"{nm} fold {f0(q['d'])}+-{f0(q['err'])} {q['sig']:.1f}s" if q else nm,fontsize=9)
    for i in range(4,max(n,4)): ax[2,i].axis('off')
    fig.suptitle(f"#{r.no} EPIC {e} P={P:.4f} dur={dur*24:.1f}h Kp {S.CV[S.cs[0]]['meta']['kp']} ({tot} dips)",fontsize=11); plt.tight_layout(); plt.savefig(f'{B}plots/l{r.no}.png',dpi=62); plt.close(fig)
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    for e in want:
        try:
            S=Star(e)
            for r in lines(e): go(r,S)
        except Exception as ex:
            import traceback; traceback.print_exc()
    print('plots done',time.strftime('%H:%M:%S'))
