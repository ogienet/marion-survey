"""every line: depth/significance in 4 curves with errors from wrong clocks, single dips, odd/even, half phase, shorter periods, length, blind ranks"""
from vl import *
HS=np.array([0.6,0.8,1.0,1.3,1.6,2.0,2.5,3.0,3.6,4.3,5.2,6.2,7.5,9.0,11.0,13.0])/24
def nulls(L,P,T0,dur,nreq,n=1500,w=0.04):
    """wrong clocks: other periods (+-15 %) and any start, the same number of dips with light, none on the listed dips; depth without shift, and best z over the same small shifts as the listed clock gets"""
    pk=packl(L); a,b=span(L); d0=[];zb=[];db=[];it=0
    x=np.arange(-w,w+1e-9,.02)
    while len(d0)<n and it<80:
        it+=1; m=3000; P1=P*(1+RNG.uniform(-.15,.15,m)); T1=a+RNG.uniform(0,1,m)*P1; d,e,k=clocks(pk,P1,T1); ok=np.isfinite(d)&(k==nreq)
        # no dip on a listed dip
        idx=np.where(ok)[0]; g=[]
        for j in idx:
            tk=np.concatenate([events(P1[j],T1[j],l.tc[0],l.tc[-1])[1] for l in L]); ph=np.abs((tk-T0+P/2)%P-P/2)
            if (ph>dur+.05).all(): g.append(j)
        g=np.array(g,int)
        if not len(g): continue
        Z=[];DD=[]
        # small shifts of the whole clock and of its period
        ks=np.maximum(1,np.round((b-a)/P1[g])); 
        for s1 in x:
            for s2 in x: dP=(s2-s1)/ks; k0=np.ceil((a-T1[g])/P1[g]); dd,ee,kk=clocks(pk,P1[g]+dP,T1[g]+s1-k0*dP); Z.append(np.where(kk==nreq,dd/ee,-9)); DD.append(dd)
        Z=np.array(Z); DD=np.array(DD); j=np.nanargmax(np.nan_to_num(Z,nan=-9),0); d0+=list(d[g]); zb+=list(Z[j,np.arange(len(g))]); db+=list(DD[j,np.arange(len(g))])
    return np.array(d0),np.array(zb),np.array(db)
def shape(S,name,ev,cut,sigs,P,T0,L0):
    """length: z of the clock for boxes of many lengths"""
    out=[]
    for h in HS:
        if h>0.35*P: continue
        L=[S.ses(name,c,h,cut,sigs,sigs+list(cut),.01) for c in S.cs]; L=[l for l in L if l is not None]; d,e,n=clocks(packl(L,.2),[P],[T0]); out.append((h*24,float(d[0]),float(d[0]/e[0])))
    return out
def run_line(S,r,verbose=True):
    e=int(r.epic); P0,T00,dur=r.period_d,r.t0_bkjd,r.dur_h/24; allr=lines(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in allr]; i=[int(x.no) for x in allr].index(int(r.no)); NO={970,968,959}; keep=[j for j,x in enumerate(allr) if int(x.no) not in NO or j==i]; cut=others([sigs[j] for j in keep],keep.index(i),extra(e)); skip=sigs+extra(e); R=dict(no=int(r.no),epic=e,P0=P0,T0=T00,dur=dur,cut=cut,cs=S.cs); long=P0>25
    LL={n:[l for l in (S.ses(n,c,dur,cut,sigs,skip) for c in S.cs) if l is not None] for n in NAMES}
    # refine on PLD+ROLL mean? use PLD first; same clock for all curves
    pg,tg=grid(P0,T00,LL['PLD']); zz=0
    for n in ('PLD','ROLL'): d,er,k=clocks(packl(LL[n]),pg,tg); zz=zz+np.nan_to_num(d/er,nan=-9)
    j=int(np.argmax(zz)); P,T0=float(pg[j]),float(tg[j]); R['P'],R['T']=P,T0; txt=[]
    for n in NAMES:
        L=LL[n]
        if not L: continue
        pk=packl(L); d0,e0,k0=clocks(pk,[P0],[T00]); d1,e1,k1=clocks(pk,[P],[T0]); nreq=int(k1[0])
        if nreq==0: R[n]=None; continue
        nd,nz,ndb=nulls(L,P,T0,dur,nreq,1500 if n in('PLD','ROLL') else 800); s=np.std(nd) if len(nd)>30 else np.nan
        ev=dipsat(L,P,T0); infl=max(1.,s/e1[0]) if np.isfinite(s) else 1.; q=dict(d0=float(d0[0]),d=float(d1[0]),e=float(e1[0]),err=float(max(s,e1[0]) if np.isfinite(s) else e1[0]),n=nreq,ev=ev,infl=float(infl),nn=len(nd),znull=float(np.max(nz)) if len(nz) else np.nan,nge=int((nz>=d1[0]/e1[0]).sum()),zb=float(d1[0]/e1[0]),mean=float(np.mean(nd)) if len(nd) else np.nan); q['sig']=q['d']/q['err']
        x=np.array([a[3] for a in ev]); u=np.array([a[4] for a in ev])*infl; kk=np.array([a[1] for a in ev]); g=np.isfinite(x); cc=np.array([a[0] for a in ev])
        o_,v_=wm(x[g&(kk%2==1)],u[g&(kk%2==1)]),wm(x[g&(kk%2==0)],u[g&(kk%2==0)]); q['odd'],q['even']=o_,v_; q['oe']=float(abs(o_[0]-v_[0])/np.hypot(o_[1],v_[1])); q['npos']=int((x[g]>0).sum()); q['camp']={int(c):(*wm(x[g&(cc==c)],u[g&(cc==c)]),int((g&(cc==c)).sum())) for c in np.unique(cc)}
        m=wm(x[g],u[g]); q['chi2']=float((((x[g]-m[0])/u[g])**2).sum()); jb=np.nanargmax(np.where(g,x/u,-99)) if g.any() else 0; gg=g.copy(); gg[jb]=False; q['wo']=wm(x[gg],u[gg]); q['share']=float((x/u**2)[jb]/np.nansum(np.where(g,x/u**2,0))) if g.any() else np.nan
        h=clocks(pk,[P],[T0+P/2]); q['half']=(float(h[0][0]),float(h[1][0]*infl),int(h[2][0]))
        R[n]=q
        txt.append(f"  {n:7s} {f0(q['d'])}+-{f0(q['err'])} = {q['sig']:.1f}s (at the listed clock {f0(q['d0'])}, formal {q['zb']:.1f}) n {q['npos']}/{q['n']} | wrong clocks: {q['nge']}/{q['nn']} as strong, best z {q['znull']:.1f} | odd/even {q['oe']:.1f}s ({f0(o_[0])}/{f0(v_[0])}) half {f0(h[0][0])}+-{f0(q['half'][1])} n{q['half'][2]} chi2 {q['chi2']:.1f} without best {f0(q['wo'][0])}+-{f0(q['wo'][1])} | "+' '.join(f"C{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in q['camp'].items()))
        txt.append('          dips '+' '.join(f"[{c} {t:.2f}: {f0(a)}+-{f0(b*infl)} f{fr:.2f}]" for (c,k,t,a,b,fr) in ev[:40] if fr>.02 or True))
    R['shape']={n:shape(S,n,None,cut,sigs,P,T0,LL[n]) for n in ('PLD','K2SFF')}
    for n,v in R['shape'].items(): b=max(v,key=lambda a:a[2]); R['T_'+n]=b[0]; txt.append(f"  length {n}: best {b[0]:.1f} h z {b[2]:.1f} depth {f0(b[1])} | "+' '.join(f"{a[0]:.1f}h:{a[2]:.1f}" for a in v))
    # shorter periods
    if P0>8:
        fr=[]
        for m in (2,3,4,5,6):
            if P/m<1: continue
            z={}
            for n in ('PLD','K2SFF'):
                if R.get(n) is None: continue
                infl=R[n]['infl']; T=[]
                for l in LL[n]:
                    k,tk=events(P/m,T0,l.tc[0],l.tc[-1])
                    for a,b in zip(k,tk):
                        if a%m==0: continue
                        i=min(max(int(round((b-l.tc[0])/l.step)),0),len(l.tc)-1); f=l.D[i]/l.full; T.append((l.c,float(b),float(-l.N[i]/l.D[i]) if f>.25 else np.nan,float(l.sd/np.sqrt(l.D[i])*infl) if f>.25 else np.nan,float(max(0,f))))
                z[n]=T
            R.setdefault('frac',{})[m]=z; a=z['PLD']; w=wm([x[2] for x in a],[x[3] for x in a]); b=z.get('K2SFF',[]); ws=wm([x[2] for x in b],[x[3] for x in b]); ng=sum(np.isfinite(x[2]) for x in a); D_=R['PLD']['d']
            txt.append(f"  P/{m} = {P/m:.3f} d: {ng} further dates with light, mean {f0(w[0])}+-{f0(w[1])} (missing by {(D_-w[0])/np.hypot(w[1],R['PLD']['err']) if ng else 0:.1f}s), K2SFF {f0(ws[0])}+-{f0(ws[1])}"+((' : '+' '.join(f"[{c} {t:.2f}: {f0(x)}+-{f0(u)}]" for c,t,x,u,f in a)) if len(a)<=9 else ''))
    # thrusters, gaps
    M={c:S.CV[c]['meta'] for c in S.cs}; th=[]
    for (c,k,t,a,b,f) in R['PLD']['ev']:
        x=M[c]['thr']; y=x[np.abs(x-t)<dur/2+CAD]; g=S.CV[c]['PLD'].t; ins=(np.abs(g-t)<dur/2).sum()/max(dur/CAD,1); bf=((g>t-dur/2-.25)&(g<t-dur/2)).sum()*CAD/.25; af=((g>t+dur/2)&(g<t+dur/2+.25)).sum()*CAD/.25; th.append((c,round(t,2),len(np.unique(np.round(y,1))),round(ins,2),round(bf,2),round(af,2)))
    R['thr']=th
    if len(th)<=14: txt.append('  (campaign, time, firings inside, share of points inside, 6 h before, 6 h after) '+' '.join(map(str,th)).replace('np.float64',''))
    # blind scan with the listed dips cut
    if verbose: print(f"#{r.no} EPIC {e} C{'/'.join(map(str,S.cs))} P {P0} ({P:.4f}) T0 {T00} ({T0:.3f}) {r.dur_h} h, Kp {M[S.cs[0]]['kp']}; cut: {[(round(a[0],4),round(a[1],2)) for a in cut]}\n"+'\n'.join(txt),flush=True)
    return R
def blind(S,e,dur,cutall,lo,hi,nmin,cmin,name='PLD',top=3):
    sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; L=[l for l in (S.ses(name,c,dur,cutall,sigs,sigs+extra(e),.01) for c in S.cs) if l is not None]; Ps,z1,z2,p1,p2=scan(L,dur,lo,hi,nmin,cmin)
    def tops(z,p):
        o=[];u=z.copy()
        for _ in range(top):
            j=int(np.argmax(u)); o.append((float(u[j]),float(Ps[j]),float(p[j])))
            for m in (1,2,3,.5,1/3): u[np.abs(Ps/Ps[j]/m-1)<.002]=0
            u[np.abs(Ps/Ps[j]-1)<.002]=0
        return o
    return tops(z1,p1),tops(z2,p2)
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    for e in want:
        T=time.time()
        try:
            S=Star(e)
            for r in lines(e):
                R=run_line(S,r); sg=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; dur=r.dur_h/24; P=R['P']
                rg=(25.,140.,3,2) if P>25 else (max(1.,3*dur),25.,4,1)
                if P>25 and len(S.cs)<2: rg=(20.,40.,2,1)
                a1,b1=blind(S,e,dur,list(R['cut'])+[(P,R['T'],dur)],*rg); R['blind']=(a1,b1); a2,b2=blind(S,e,dur,list(R['cut'])+[(P,R['T'],dur)],*rg,name='K2SFF'); R['blindS']=(a2,b2)
                k=lambda v:' '.join(f"z{x[0]:.1f}@P{x[1]:.3f},T{x[2]:.2f}" for x in v)
                print(f"  full search {rg[0]:.0f}-{rg[1]:.0f} d with the listed dips cut out: PLD dips {k(a1)} | brightenings {k(b1)} || K2SFF dips {k(a2)} | brightenings {k(b2)}",flush=True)
                pickle.dump(R,open(f"{B}out/ev{r.no}.pkl",'wb'))
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
