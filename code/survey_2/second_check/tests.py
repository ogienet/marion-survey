"""my own tests per line, on the PLD curve (no roll position used), the roll-model curve and K2SFF:
 depth at the given clock (joint fit) with errors from shifted clocks and from random clocks of other periods; odd/even; half phase and whole phase; campaigns; thirds; jackknife (leave the best one / two dips out);
 thruster firings (cadences near firings removed); brightness wave at P, P/2, 2P; length and V-shape (trapezoids fitted jointly); small period/epoch error; blind search of the star with and without the listed clocks."""
import run_sig as rs
from run_sig import *
import pld, pickle
from search import scan,pack
from astropy.timeseries import LombScargle
EX={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+"out/extra.json")).items()} if os.path.exists(B+'out/extra.json') else {}
PR={}   # filled from out/prots.json
if os.path.exists(B+'out/prots.json'): PR={int(k):v for k,v in json.load(open(B+'out/prots.json')).items()}
def getQ(e,rows,cs,sigs,ch,med):
    fn=f'{B}out/Q_{e}.pkl'
    if os.path.exists(fn): return pickle.load(open(fn,'rb'))
    Q=[]
    for c in cs:
        h=dict(ch[str(c)]); h['prots']=PR.get(e,h['prots']); q=pld.campaign(e,c,sigs,med,h); q.thr2=np.sort(q.o.t[((q.o.q&(1048576|524288))>0)&np.isfinite(q.o.t)]); q.des=np.sort(q.o.t[((q.o.q&32)>0)&np.isfinite(q.o.t)]); q.pcs=(q.o.pc1[q.g],q.o.pc2[q.g]); del q.o; Q.append(q)
    pickle.dump(Q,open(fn,'wb')); return Q
def trap(t,tc,T,f):
    """trapezoid of total length T, flat part f*T, depth 1, averaged over the exposure"""
    sub=(np.arange(7)-3)/7*EXPO; x=np.abs(t[:,None]+sub-tc); fl=f*T/2; ed=T/2; y=np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))); return y.mean(1)
def shape(L,P,Tb,dur):
    best=[]
    TT=dur*np.array([.5,.65,.8,1.,1.2,1.45,1.75,2.1,2.6,3.2,4.0]); TT=TT[(TT<=min(0.42,0.45*P))]
    for T in np.unique(np.round(TT,4)):
        for f in (1.0,0.8,0.6,0.4,0.2,0.0):
            for dt in np.arange(-0.02,0.0201,0.005):
                n=0.;d=0.;nc=0
                for o in L:
                    k,tk=events(P,Tb+dt,o.tc[0],o.tc[-1]); S=np.zeros(len(o.t))
                    for a in tk:
                        i0,i1=np.searchsorted(o.t,[a-T/2-EXPO,a+T/2+EXPO])
                        if i1>i0: S[i0:i1]+=trap(o.t[i0:i1],a,T,f)
                    qS=o.Q.T@S; n+=-(S@o.r)/o.seff**2; d+=(S@S-qS@qS)/o.seff**2
                if d>0 and n>0: best.append((n*n/d,T,f,dt,n/d))
    if not best: return dict(best=(0,0,0,0,0),box=(0,0,0,0,0),vee=(0,0,0,0,0),Tlo=0,Thi=0,flo=0,fhi=0)
    best.sort(reverse=True); b=best[0]; bx=max([x for x in best if x[2]==1.0],default=(0,0,0,0,0)); v=max([x for x in best if x[2]==0.0],default=(0,0,0,0,0)); infl=1.
    ok=[x for x in best if x[0]>b[0]-1.0]; return dict(best=b,box=bx,vee=v,Tlo=min(x[1] for x in ok),Thi=max(x[1] for x in ok),flo=min(x[2] for x in ok),fhi=max(x[2] for x in ok))
def lsearch(L,dur,lo,hi,nmin=3):
    T=L[-1].tc[-1]-L[0].tc[0]; r=(dur/2)/T; n=int(np.log(hi/lo)/r); Ps=lo*np.exp(np.arange(n)*r); a=pack(L); zd,za,p1,p2=scan(Ps,a[0],a[1],a[2],L[0].step,a[3],a[4],a[5],max(0.01,dur/5),nmin); j=int(np.argmax(zd)); return dict(z=float(zd[j]),P=float(Ps[j]),T=float(p1[j]),anti=float(za.max()),Panti=float(Ps[np.argmax(za)]))
def wave(qs,sigs,P):
    """sine amplitudes with dips cut out, slow trend only (8 d spline + roll or PLD terms kept); amplitude at P against the amplitudes at neighbouring frequencies"""
    out=[]
    for m,nm in ((1.,'P'),(.5,'P/2'),(2.,'2P')):
        P1=P*m
        if P1>9: out.append((nm,np.nan,np.nan,np.nan)); continue
        res=[]
        for q in qs:
            g=q.good&~in_dips(q.t,sigs,0.02); t=q.t[g]; S=spline_basis(t,8.0); nT=q.nT; A=np.hstack([S,q.A[g][:,nT:]]); pen=np.r_[np.zeros(S.shape[1]),getattr(q,'pen',np.zeros(q.A.shape[1]))[nT:]]; B_=pld.bmat(A,pen); y=q.y[g]; r=y-B_@(B_.T@y)
            f0_=1/P1; df=1/(t[-1]-t[0]); fs=f0_+df*np.r_[0,np.arange(-14,14.1,0.5)]
            fs=fs[fs>0.09]; Z=[]
            for f in fs:
                M=np.c_[np.cos(2*np.pi*f*(t-q.Tb)),np.sin(2*np.pi*f*(t-q.Tb))]; M2=M-B_@(B_.T@M); k=np.linalg.solve(M.T@M2,M.T@r); Z.append(k)
            res.append((fs,np.array(Z)))
        a=np.array([z[0] for _,z in res]); am=np.hypot(*a.mean(0)) if len(a)>1 else np.hypot(*a[0]); bg=np.median(np.concatenate([np.hypot(*z[1:][np.abs(np.r_[fs[1:]]-1/P1)>1.2*(fs[2]-fs[1])*2].T) for fs,z in res])); out.append((nm,float(np.mean([np.hypot(*x) for x in a])),float(bg),float(np.mean([x[0] for x in a]))))
    return out
def run(e):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; med=float(np.median([s[2] for s in sigs])); Q=getQ(e,rows,cs,sigs,ch,med)
    own=[own_campaign(e,c,dict(ch[str(c)],prots=PR.get(e,ch[str(c)]['prots']))) for c in cs]; S=[sff_campaign(e,c,dict(ch[str(c)],prots=PR.get(e,ch[str(c)]['prots']))) for c in cs]
    for q in Q: q.nT=np.hstack([spline_basis(q.t,q.dt)]+harm(q.t,PR.get(e,[]))).shape[1]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=others(sigs,i,EX.get(e,[])); R=dict(no=int(r.no),epic=e,P=P,T0=T0,dur=dur)
        SETS=dict(pld=pld.pset(Q,dur,oth or None),roll=lcset(own,dur,oth or None),sff=lcset(S,dur,oth or None)); s=f"#{r.no} {e} C{r.campaigns} P={P} {r.dur_h}h"
        for nm,L in SETS.items():
            a=stats(L,P,T0,dur,800); x=exact(L,P,T0,dur); infl=max(1.0,a['rand_std'],a['err']/a['ferr0']) if np.isfinite(a['rand_std']) else max(1.0,a['err']/a['ferr0']); ev=[(c,k,t,d,u*infl,f) for c,k,t,d,u,f in clock(L,P,T0)[2]]; g=grp(ev)
            er=max(a['err'],a['ferr0']*a['rand_std']) if np.isfinite(a['rand_std']) else a['err']
            # phase of the deepest other clock, half phase with free offset
            N=a['N']; h=clock_fast(L,P,T0+P/2)[0][0]; off=np.arange(-.06*P,.0601*P,0.01); hh=clock_fast(L,P,T0+P/2+off); hz=np.nan_to_num(hh[0]/hh[1],nan=-9); j=int(np.argmax(hz))
            dd=np.array([q[3] for q in ev]); uu=np.array([q[4] for q in ev]); sn=dd/uu; od=np.argsort(-dd/uu**2); w1=wmean(dd[od[1:]],uu[od[1:]]) if len(dd)>1 else (np.nan,np.nan); w2=wmean(dd[od[2:]],uu[od[2:]]) if len(dd)>2 else (np.nan,np.nan)
            R[nm]=dict(d=a['depth0'],dx=x[0],err=er,errs=a['err'],zc=a['zcal'],zr=a['zcalr'],off=a['off'],dref=a['depth'],n=a['ndips'],npos=g['npos'],oth=a['deepest_other'],othph=a['deepest_other_ph']/P,no=a['n_other'],rk=a['rankd'],rge=a['rand_ge'],oe=g['oe'],odd=g['odd'],even=g['even'],chi2=g['chi2'],half=h/er,halfd=h,halfb=(float(off[j]/P),float(hh[0][j]),float(hh[0][j]/er)),camp=g['camp'],wo1=w1,wo2=w2,ev=ev,z1=float(sn.max()))
            q=R[nm]; s+=f"\n   {nm:4s} {f0(q['d'])}+-{f0(er)} ({q['d']/er:.1f}s z{q['zc']:.1f}; best {q['off']:+.3f} {f0(q['dref'])}) n {q['npos']}/{q['n']} other {f0(q['oth'])}@{q['othph']:.2f} rk {q['rk']}/{q['no']} r{q['rge']}/800 oe {q['oe']:.1f} ({f0(q['odd'][0])}/{f0(q['even'][0])}) half {f0(h)} ({q['half']:.1f}s; best near {q['halfb'][0]:+.3f}P {q['halfb'][2]:.1f}s) chi2 {q['chi2']:.0f} w/o best {f0(w1[0])}+-{f0(w1[1])} w/o 2 {f0(w2[0])}+-{f0(w2[1])} | "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}" for c,v in g['camp'].items())
        L=SETS['pld']
        # period/epoch error: grid
        span=max(q.t[-1] for q in Q)-min(q.t[0] for q in Q); nc=max(1,span/P); tm=0.5*(max(q.t[-1] for q in Q)+min(q.t[0] for q in Q)); dPs=np.linspace(-1,1,41)*0.08/nc; best=(-9,)
        for dP in dPs:
            Tm=T0+np.round((tm-T0)/P)*P; T1=Tm-np.round((tm-T0)/P)*(P+dP); d,u,_=clock_fast(L,P+dP,T1+np.arange(-.05,.0501,.005)); z=np.nan_to_num(d/u,nan=-9); j=int(np.argmax(z)); best=max(best,(float(z[j]),float(P+dP),float((np.arange(-.05,.0501,.005))[j]),float(d[j])))
        z0=clock_fast(L,P,T0); R['pbest']=best; s+=f"\n   free period: z {best[0]:.1f} at P {best[1]:.5f} shift {best[2]:+.3f} d ({f0(best[3])}); given clock z {z0[0][0]/z0[1][0]:.1f}"
        # thrusters: drop cadences next to firings; share of dips with a firing inside
        t=''
        for nm,qs,mkf in (('pld',Q,lambda q,g:pld.mkb(q.t,q.y,q.A,q.pen,g,dur,'x')),('roll',own,lambda q,g:mk(q.t,q.y,q.A,g,dur,'x'))):
            LL=[]; near=[]; 
            for q0,q in zip(Q,qs):
                g=q.good.copy(); g&=~in_dips(q.t,oth,0.03) if oth else True; th=q0.thr2; 
                if len(th): g&=np.min(np.abs(q.t[:,None]-th[None,:]),1)>1.6*CAD
                l=mkf(q,g); l.full=l.full*0.5; LL.append(l)
                k,tk=events(P,T0,q.t[0],q.t[-1]); near+=[len(th)>0 and np.min(np.abs(th-x))<dur/2+CAD/2 for x in tk]
            a=clock_fast(LL,P,T0); N=nullscan(LL,P,T0,dur); er=float(np.nanstd(N['d0'])); R['thr_'+nm]=(float(a[0][0]),er,int(a[2][0]),float(np.mean(near))); t+=f" {nm} without cadences next to firings {f0(a[0][0])}+-{f0(er)} (n{a[2][0]});"
        ev=R['pld']['ev']; nr=np.array([any(len(q.thr2) and np.min(np.abs(q.thr2-x[2]))<dur/2+CAD/2 for q in Q if f'c{q.c}'==x[0]) for x in ev]); dd=np.array([x[3] for x in ev]); uu=np.array([x[4] for x in ev]); a1=wmean(dd[nr],uu[nr]); a2=wmean(dd[~nr],uu[~nr]); R['thr']=(float(np.mean(near)),P/THRP,a1,a2,int(nr.sum())); s+=f"\n   thrusters: P = {P/THRP:.3f} cycles, firing inside {np.mean(near):.2f} of dips; dips with {f0(a1[0])}+-{f0(a1[1])} (n{nr.sum()}) without {f0(a2[0])}+-{f0(a2[1])};"+t
        tw=[(k,clock_fast(L,P,T0+k*THRP)) for k in range(-6,7) if k and abs(k)*THRP>dur+.03 and abs(k)*THRP<P-dur-.03]; tv=np.array([float(x[1][0][0]) for x in tw]); R['twins']=[(k,float(x[0][0])) for k,x in tw]; s+=f"\n   same clock moved by whole thruster cycles (-6..6): mean {f0(np.mean(tv)) if len(tv) else '-'} rms {f0(np.std(tv)) if len(tv) else '-'} highest {f0(tv.max()) if len(tv) else '-'}"
        # wave
        for q in Q: q.Tb=T0
        W=wave(Q,sigs,P); R['wave']=W; s+='\n   wave (ppm, background): '+' '.join(f"{a}:{f0(b)}({f0(c)}) cos {f0(d)}" for a,b,c,d in W)
        sh=shape(L,P,T0,dur); R['shape']=sh; b,bx,v=sh['best'],sh['box'],sh['vee']; s+=f"\n   shape: best T {b[1]*24:.1f} h flat {b[2]:.1f} depth {f0(b[4])} (z2 {b[0]:.0f}); box {bx[1]*24:.1f} h z2 {bx[0]:.0f}; V {v[1]*24:.1f} h z2 {v[0]:.0f}; within 1: T {sh['Tlo']*24:.1f}-{sh['Thi']*24:.1f} flat {sh['flo']:.1f}-{sh['fhi']:.1f}"
        # blind search
        hi=min(36.,max(q.t[-1]-q.t[0] for q in Q)/2.05); al=pld.pset(Q,dur); a=lsearch(al,dur,0.45,hi); cut=pld.pset(Q,dur,sigs+EX.get(e,[])); b=lsearch(cut,dur,0.45,hi); sc=clock_fast(lcset(S,dur,sigs+EX.get(e,[])),b['P'],b['T'])[0:2]; R['blind']=a; R['blind_cut']=b; s+=f"\n   blind search: strongest z {a['z']:.1f} P {a['P']:.4f} (ratio {a['P']/P:.4f}); with listed clocks cut out z {b['z']:.1f} P {b['P']:.4f} T0 {b['T']:.3f} (K2SFF z {float(sc[0][0]/sc[1][0]):.1f}); strongest brightening {b['anti']:.1f}"
        print(s,flush=True); pickle.dump(R,open(f'{B}out/t{r.no}.pkl','wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
