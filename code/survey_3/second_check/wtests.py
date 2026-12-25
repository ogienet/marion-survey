"""rival clocks, period multiples, thruster twins, duration and time trends, all in the best-weight own curve (place2.py), K2SFF beside it"""
import run_sig as rs
from run_sig import *
import place2, pickle, io, contextlib
from search import scan,pack
THRC=12*CAD
def rs_(L,dur,lo,hi,nmin=3,mind=0.5):
    T=L[-1].tc[-1]-L[0].tc[0]; r=(dur/2)/T; n=int(np.log(hi/lo)/r); Ps=lo*np.exp(np.arange(n)*r); a=pack(L); return Ps,scan(Ps,a[0],a[1],a[2],L[0].step,a[3],a[4],a[5],max(0.01,dur/5),nmin)
def z_(L,P,T): d,e,n=clock_fast(L,P,T); return float(d[0]),float(d[0]/e[0]),int(n[0])
def go(e):
    with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,keep=False,nn=60)
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; out,W,_=ret[int(r.no)]; oth=[s for j,s in enumerate(sigs) if j!=i]
        for q in W: np.savez(f'{B}out/wlc_{r.no}_c{q.c}.npz',t=q.t,y=q.y,good=q.good,s=q.s,b=q.b)
        L=lcset(W,dur,oth) if oth else lcset(W,dur); F=lcset(S,dur,oth) if oth else lcset(S,dur); N=nullscan(L,P,T0,dur); off=N['claimr'][2]; Tb=T0+off; d0=N['claimr'][0]; zc=N['claimr'][0]/N['claimr'][1]; er=float(np.nanstd(N['d0']))
        M=lcset(W,dur,sigs); MF=lcset(S,dur,sigs); res=dict(z=zc)
        s=f"#{r.no} {e} P={P}: z {zc:.1f}"
        Ps,(zd,za,p1,p2)=rs_(M,dur,P/1.6,P*1.6); j=np.argmax(zd); k=np.argmax(za); res.update(near_dip=float(zd[j]),near_dipP=float(Ps[j]),near_anti=float(za[k])); s+=f" | same period range: best other dip clock {zd[j]:.1f} (P {Ps[j]:.4f}), best brightening {za[k]:.1f}"
        span=min(30.,max(q.t[-1]-q.t[0] for q in W)/2.05); Ps,(zd,za,p1,p2)=rs_(M,dur,0.45,span); j=np.argmax(zd); k=np.argmax(za); a=z_(MF,Ps[j],p1[j]); res.update(all_dip=float(zd[j]),all_dipP=float(Ps[j]),all_dipT=float(p1[j]),all_dip_sff=a[1],all_anti=float(za[k])); s+=f" | all periods 0.45-{span:.0f} d: best other dip clock {zd[j]:.1f} (P {Ps[j]:.4f} T0 {p1[j]:.3f}, K2SFF z {a[1]:.1f}), best brightening {za[k]:.1f}"
        # shape of the period peak with the claimed dips in
        t=[]; 
        for lab,P1,sh in (('other half',P,P/2),('even',2*P,0),('odd',2*P,P),('1/3',P,P/3),('2/3',P,2*P/3)):
            x=z_(L,P1,Tb+sh); t.append(f'{lab}:{f0(x[0])}(z{x[1]:.1f})'); res[lab]=x
        s+='\n     multiples: '+' '.join(t)
        tw=[z_(L,P,Tb+k*THRC)[0] for k in range(-8,9) if k!=0 and abs(k*THRC)>dur+0.02 and abs(k*THRC)<=P/2+1e-6]; res['twins']=tw
        s+=f' | thruster twins: mean {f0(np.mean(tw))} max {f0(np.max(tw))} (err {f0(er)})' if tw else ''
        t=[]
        for f in (0.5,0.75,1.0,1.35,1.8,2.5): LL=lcset(W,dur*f,oth) if oth else lcset(W,dur*f); x=z_(LL,P,Tb); t.append(f'{dur*f*24:.1f}h:{f0(x[0])}(z{x[1]:.1f})')
        s+=' | length '+' '.join(t)
        infl=max(1.,er/N['claimr'][1]); ev=[(a,k,t_,x,q_*infl,f) for a,k,t_,x,q_,f in clock(L,P,Tb)[2]]; tt=np.array([x[2] for x in ev]); dd=np.array([x[3] for x in ev]); ee=np.array([x[4] for x in ev]); qs=np.quantile(tt,[0,1/3,2/3,1]); fm=lambda m:'%s+-%s(n%d)'%(f0(wmean(dd[m],ee[m])[0]),f0(wmean(dd[m],ee[m])[1]),m.sum()) if m.sum() else '-'
        s+='\n     thirds '+' '.join(fm((tt>=qs[i])&(tt<=qs[i+1])) for i in range(3)); near=[]
        for a,k,t_,x,q_,f in ev:
            q=[q for q in W if f'c{q.c}'==a][0]; near.append(len(q.thr)>0 and np.min(np.abs(q.thr-t_))<dur/2+CAD)
        near=np.array(near); s+=f' | at thruster firings {fm(near)} away from them {fm(~near)}'; res['near']=(wmean(dd[near],ee[near]),int(near.sum()),wmean(dd[~near],ee[~near]),int((~near).sum()))
        res['ev']=ev; res['off']=off; res['err']=er; res['d']=d0; print(s,flush=True); pickle.dump(res,open(f'{B}out/wt_{r.no}.pkl','wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: go(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
