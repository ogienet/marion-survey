"""the four light curves (PLD, ROLL, K2SFF, EVEREST) averaged dip by dip, weights from their blind scatter: takes away what only one reduction does.  Then clock, single dips, wrong clocks and scrambled-noise search as before."""
from vl import *
from ev import nulls
from fap import roll
def mean_ses(S,dur,cut,sigs,skip,names=NAMES,step=.01):
    out=[]
    for c in S.cs:
        L=[S.ses(n,c,dur,cut,sigs,skip,step) for n in names]; L=[l for l in L if l is not None]
        sc=[]
        for l in L:
            d=-l.N/np.maximum(l.D,1e-9); m=l.ok&~in_dips(l.tc,skip,.04+dur/2); v=d[m]; sc.append(1.4826*np.median(np.abs(v-np.median(v))))
        sc=np.array(sc); use=sc<2.0*sc.min(); a=max(l.tc[0] for l in L); b=min(l.tc[-1] for l in L); tc=np.arange(a,b,step); num=np.zeros(len(tc)); den=np.zeros(len(tc)); DD=np.zeros(len(tc))
        for l,s,u in zip(L,sc,use):
            if not u: continue
            i=np.clip(np.round((tc-l.tc[0])/step).astype(int),0,len(l.tc)-1); ok=l.D[i]>.35*l.full; w=np.where(ok,1/s**2,0); num+=w*np.where(ok,-l.N[i]/np.maximum(l.D[i],1e-9),0); den+=w; DD+=w*np.where(ok,l.D[i],0)
        o=SE(); o.c=c; o.name='MEAN'; o.dur=dur; o.step=step; o.tc=tc; o.full=full(dur); g=den>.5*max(den.max(),1e-30); o.D=np.where(g,DD/np.maximum(den,1e-30),0); o.N=np.where(g,-num/np.maximum(den,1e-30)*o.D,0)
        z=-o.N/np.sqrt(np.maximum(o.D,1e-12)); o.ok=o.D>.35*o.full; m=o.ok&~in_dips(tc,skip,.04+dur/2); v=z[m]
        for _ in range(8): sd=np.std(v); v=v[np.abs(v-v.mean())<4*sd]
        o.sd=float(np.std(v)); o.z=np.where(o.ok,z/o.sd,0); o.used=[l.name for l,u in zip(L,use) if u]; out.append(o)
    return out
if __name__=='__main__':
    nre=int(sys.argv[1]); 
    for no in [int(x) for x in sys.argv[2:]] or [int(x) for x in LIST.no]:
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; skip=sigs+extra(e); L=mean_ses(S,dur,R['cut'],sigs,skip); pk=packl(L)
        pg,tg=grid(P,T0,L,.03); d,er,k=clocks(pk,pg,tg); j=int(np.nanargmax(np.nan_to_num(d/er,nan=-9))); P1,T1=pg[j],tg[j]; d0,e0,k0=clocks(pk,[P],[T0]); nd,nz,nb_=nulls(L,P,T0,dur,int(k0[0]),1200); s=max(np.std(nd),e0[0]) if len(nd)>30 else e0[0]; ev=dipsat(L,P,T0); infl=max(1,s/e0[0]); x=np.array([a[3] for a in ev]); u=np.array([a[4] for a in ev])*infl; g=np.isfinite(x); jb=int(np.nanargmax(np.where(g,x/u,-99))); gg=g.copy(); gg[jb]=False; wo=wm(x[gg],u[gg])
        t=f"#{no} {e} P {P:.3f}: mean of the curves {f0(d0[0])}+-{f0(s)} = {d0[0]/s:.1f}s ; {int((nz>=d0[0]/e0[0]).sum())}/{len(nz)} wrong clocks as strong (best {nz.max() if len(nz) else np.nan:.1f}); without best dip {f0(wo[0])}+-{f0(wo[1])} ({wo[0]/wo[1]:.1f}s); "+(' '.join(f"[{a[2]:.2f}: {f0(a[3])}+-{f0(a[4]*infl)}]" for a in ev) if len(ev)<9 else f"{int((x[g]>0).sum())}/{int(g.sum())} positive")+' used '+'/'.join(sorted(set(sum([l.used for l in L],[]))))
        R['MEAN']=dict(d=float(d0[0]),err=float(s),sig=float(d0[0]/s),wo=wo,ev=ev,infl=infl,nge=int((nz>=d0[0]/e0[0]).sum()),nn=len(nz)); pickle.dump(R['MEAN'],open(f'{B}out/avg{no}.pkl','wb'))
        if nre:
            cutall=list(R['cut'])+[(P,T0,dur)]; single=len(S.cs)==1; rg=(25.,140.,3,2) if P>25 else (max(1.,3*dur),25.,4,1); Lc=mean_ses(S,dur,cutall,sigs,skip); Ps,z1,z2,p1,p2=scan(L,dur,P*.999,P*1.001,rg[2],rg[3],2.); zl=float(z1.max()); rng=np.random.default_rng(no+7); mx=[]
            Ps,z1,z2,p1,p2=scan(Lc,dur,rg[0],rg[1],rg[2],rg[3],2.); real=(float(z1.max()),float(z2.max()))
            for i in range(nre): Ps,z1,z2,p1,p2=scan(roll(Lc,rng,single),dur,rg[0],rg[1],rg[2],rg[3],2.); mx+=[float(z1.max()),float(z2.max())]
            mx=np.array(mx); t+=f" | full search: listed z {zl:.1f}; same star unscrambled, listed dips cut: dips {real[0]:.1f}, brightenings {real[1]:.1f}; scrambled {mx.mean():.2f}+-{mx.std():.2f}, highest {mx.max():.1f}, {int((mx>=zl).sum())}/{len(mx)} as strong"; pickle.dump((zl,mx,real),open(f'{B}out/favg{no}.pkl','wb'))
        print(t,flush=True)
