"""a second own light curve that does not use the roll position at all: the aperture sum explained by the share of light in each pixel (first and second order) + spline, with ridge penalties.
   Aperture, penalties and spline step are chosen blind: smallest scatter of single-event depths outside the claimed dips.
   The ridge fit is written as a projector  I-BB'  so that the dip is still fitted together with everything else (same single-event sums as in lib.py)."""
import run_sig as rs
from run_sig import *
import pickle
RMAX={216372661:1.8,211906884:2.7}
def bmat(A,pen):
    """A columns with ridge penalties pen (0 = free, tiny jitter): returns B with  I-BB' = residual maker"""
    M=A.T@A; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); L=np.linalg.cholesky(M); return np.linalg.solve(L,A.T).T
def mkb(t,y,A,pen,g,dur,name,step=0.005):
    o=LC(); o.name=name; o.dur=dur; o.good=g; o.t=t[g]; o.y=y[g]; o.Q=bmat(A[g],pen); o.r=o.y-o.Q@(o.Q.T@o.y); o.step=step
    o.tc,o.N,o.D,o.full=ses(o.t,o.r,o.Q,dur,step); ok=o.D>0.4*o.full; z=(o.N/np.sqrt(np.maximum(o.D,1e-12)))[ok]; o.seff=1.4826*np.median(np.abs(z-np.median(z))); o.srms=np.std(z); return o
def clip(y,A,pen,dn,up=4.0,nit=6):
    g=np.ones(len(y),bool)
    for _ in range(nit):
        Ag=A[g]; M=Ag.T@Ag; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); r=y-A@np.linalg.solve(M,Ag.T@y[g]); sg=1.4826*np.median(np.abs(r[g]-np.median(r[g])))
        L=np.r_[0,r[:-1]]; R=np.r_[r[1:],0]; bad=r>up*sg; bad|=(r>2.5*sg)&(np.r_[False,bad[:-1]]|np.r_[bad[1:],False]); bad|=(r<-dn*sg)&(L>-1.5*sg)&(R>-1.5*sg); bad|=np.abs(r)>40*sg
        if (bad==~g).all(): break
        g=~bad
    return g,sg,r
def regress(o,ap,g,nseg,n2):
    cc=satcols(o); m=ap>0; mm=m.copy(); mm[:,cc]=False; X=o.g[g][:,mm]; X=np.hstack([X]+[np.nansum(np.where(m[:,c],o.g[g][:,:,c],0),1)[:,None] for c in cc if m[:,c].any()]) if len(cc) else X; X=np.where(np.isfinite(X),X,0); tot=X.sum(1); F=X/tot[:,None]; keep=np.median(F,0)>0.002; F=F[:,keep]; F=F-F.mean(0); s=F.std(0)+1e-12
    i,j=np.triu_indices(F.shape[1]); f2=(F[:,i]*F[:,j]); f2=f2-f2.mean(0); u,sv,_=np.linalg.svd(f2/ (f2.std(0)+1e-15),full_matrices=False) if f2.shape[1]<=len(F) else (None,None,None)
    u2=u[:,:n2]*np.sqrt(len(F)); u1,s1,_=np.linalg.svd(F,full_matrices=False); u1=u1[:,s1>1e-9*s1[0]][:,:30]*np.sqrt(len(F));  H=hats(o.t[g],(o.t[g][-1]-o.t[g][0])/nseg)
    A1=np.hstack([H*u1[:,k:k+1] for k in range(u1.shape[1])]); A2=np.hstack([H*u2[:,k:k+1] for k in range(u2.shape[1])]); return A1,A2
def campaign(e,c,sigs,dur,ch=None,o=None):
    if o is None: o=load_tpf(e,c); roll_pos(o)
    cen=ch['cen']; g=o.g0; t=o.t[g]; best=None; dn=DN.get(int(e),4.5); P=ch['prots']
    for r in ((102.1,102.6,103.2,104.0) if len(satcols(o)) else (1.2,1.45,1.7,2.1,2.6,3.2,4.0)):
        if r%100>RMAX.get(int(e),99): continue   # crowded: a wide aperture takes in the light of neighbours, which makes the scatter in ppm small and the dips shallow
        ap=aperture(o,*cen,r)
        if ap.sum()<4: continue
        y=np.nansum(o.g[g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; A1,A2=regress(o,ap,g,5,16); s0=np.std(np.diff(y))/np.sqrt(2)
        for dt in (((0.15,0.2,0.3) if int(e) in FAST else (0.75,1.0,1.5,2.5) if any(x in os.environ.get('K2LIST','') for x in ('list_b','list_comp','list_c2','list_d')) else (0.5,0.75,1.25) if dur<4.5/24 else (1.25,2.0,3.0)) if r in (2.1,102.6) or best is None else (best[2],)):
            S=np.hstack([spline_basis(t,dt)]+harm(t,P))
            for l1,l2 in ((1e-2,1e-1),(1e-1,1e0),(1e0,1e1)):
                A=np.hstack([S,A1,A2]); pen=np.r_[np.zeros(S.shape[1]),np.full(A1.shape[1],l1),np.full(A2.shape[1],l2)]*1.0
                gd,sg,_=clip(y,A,pen,dn); L=mkb(t,y,A,pen,gd,dur,'x'); m=(L.D>0.5*L.full)&~in_dips(L.tc,sigs,0.05); d=-(L.N/np.maximum(L.D,1e-9))[m]; sc=1.4826*np.median(np.abs(d-np.median(d))) if m.sum()>50 else 9e9
                if best is None or sc<best[0]: best=(sc,r,dt,l1,l2,y,A,pen,gd,sg,med)
    q=Camp(); q.o=o; q.c=c; q.g=g; q.t=t; q.scat,q.r,q.dt,q.l1,q.l2,q.y,q.A,q.pen,q.good,q.sg,q.med=best; q.s=o.s[g]; q.thr=np.sort(o.t[o.thr&np.isfinite(o.t)]); return q
def pset(qs,dur,mask=None,pad=0.03):
    L=[]
    for q in qs:
        g=q.good.copy()
        if mask: g&=~in_dips(q.t,mask,pad)
        L.append(mkb(q.t,q.y,q.A,q.pen,g,dur,f'c{q.c}'))
    return L
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try:
            rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; med=float(np.median([s[2] for s in sigs])); Q=[campaign(e,c,sigs,med,ch[str(c)]) for c in cs]
            for i,r in enumerate(rows):
                P,T0,dur=sigs[i]; oth=others(sigs,i); L=pset(Q,dur,oth or None); s=stats(L,P,T0,dur,600); infl=max(s['rand_std'],0.5); ev=dips(L,P,T0+s['off'],infl); g=grp(ev); h=clock_fast(L,P,T0+s['off']+P/2)
                print(f"#{r.no} {e} PLD P={P} n {s['ndips']} at clock {f0(s['depth0'])} refined {f0(s['depth'])}+-{f0(s['err'])} ({s['sig0']:.1f}/{s['sig']:.1f}s, zcal {s['zcal']:.1f}/{s['zcalr']:.1f}) deepest other {f0(s['deepest_other'])} rank {s['rankd']}/{s['n_other']} rand {s['rand_ge']}/600 | "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in g['camp'].items())+f" | oe {g['oe']:.1f} chi2 {g['chi2']:.0f}/{g['n']-1} pos {g['npos']}/{g['n']} half {f0(h[0][0])} | "+' '.join(f"c{q.c}: r{q.r} dt{q.dt} l{q.l1:g} scat {q.scat*1e6:.0f} (roll {ch[str(q.c)]['scat']*1e6:.0f})" for q in Q),flush=True)
                pickle.dump(dict(no=int(r.no),s={k:s[k] for k in s if k!='N'},g=g,ev=ev,half=float(h[0][0]),scat=[(q.c,q.scat,ch[str(q.c)]['scat']) for q in Q]),open(f'{B}out/pld{r.no}.pkl','wb'))
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
