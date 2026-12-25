"""which other periods explain the seen dips?  every period P' (4-1200 d) that hits all seen dips; dates with light where P' asks for a dip that is not among the seen ones are measured.
plus the shape of the dips: trapezoid fitted to all dips at once and box length for every single dip"""
from vl import *
from ev import run_line
def trap(t,tc,T,f):
    sub=(np.arange(7)-3)/7*EXPO; x=np.abs(t[:,None]+sub-tc); fl=f*T/2; ed=T/2; return np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
want=[int(x) for x in sys.argv[1:]] or [951,952,953,955,957,958,961,963,965,966,969,972,977,979,964,974,978]
for no in want:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; cut=R['cut']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; ev=[a for a in R['PLD']['ev'] if np.isfinite(a[3])]; s=f"#{no} {e} P {P:.4f}:"
    if P>25:
        t=np.array([a[2] for a in ev]); base=t[-1]-t[0]; ok=[]
        L=[S.ses('PLD',c,dur,cut,sigs,sigs+list(cut)) for c in S.cs]; LS=[S.ses('EVEREST',c,dur,cut,sigs,sigs+list(cut)) for c in S.cs]; D=R['PLD']['d']; dE=R['EVEREST']['d'] if R.get('EVEREST') else np.nan
        for m in range(1,400):
            P1=base/m
            if P1<2.5: break
            k=(t-t[0])/P1
            if np.max(np.abs(k-np.round(k))*P1)>0.06: continue
            x=[];u=[];xe=[];ue=[];tt=[]
            for l,le in zip(L,LS):
                for a in dipsat([l],P1,t[0]):
                    if np.min(np.abs(a[2]-t))<.2 or not np.isfinite(a[3]): continue
                    x.append(a[3]);u.append(a[4]*R['PLD']['infl']);tt.append(a[2])
                if le is not None:
                    for a in dipsat([le],P1,t[0]):
                        if np.min(np.abs(a[2]-t))<.2 or not np.isfinite(a[3]): continue
                        xe.append(a[3]);ue.append(a[4]*R['EVEREST']['infl'])
            w=wm(x,u); we=wm(xe,ue); mis=(D-w[0])/w[1] if len(x) else 0.; mie=(dE-we[0])/we[1] if len(xe) else 0.; ok.append((P1,len(x),w[0],w[1],mis,mie,tt))
        s+=' other periods that hit all seen dips and are NOT excluded at 3 sigma: '+(' ; '.join(f"{a[0]:.3f} d ({a[1]} further dates"+(f": {f0(a[2])}+-{f0(a[3])}, missing by {a[4]:.1f}s, EVEREST {a[5]:.1f}s, at {' '.join('%.2f'%v for v in a[6][:5])}" if a[1] else '')+')' for a in ok if a[4]<3.0 and abs(a[0]/P-1)>.002) or 'none'); s+=f" | next best excluded: "+' ; '.join(f"{a[0]:.2f} d by {a[4]:.1f}s" for a in sorted([a for a in ok if a[4]>=3. and abs(a[0]/P-1)>.002],key=lambda a:a[4])[:4])
    print(s)
    for nm in ('PLD','EVEREST'):
        O=[S.prep(nm,c,cut,sigs) for c in S.cs]; best=[]
        if any(o is None for o in O): continue
        sd=[S.ses(nm,c,dur,cut,sigs,sigs+list(cut)).sd for c in S.cs]
        for T in np.array([0.5,.7,.9,1.1,1.35,1.6,1.9,2.2,2.6,3.,3.5,4.,4.6,5.3,6.,7.,8.,9.,10.,11.,12.,13.5,15.])/24:
            if T>.3*P: continue
            for f in (0.,.3,.6,.8,.95):
                for dt in (-.04,-.03,-.02,-.01,0,.01,.02,.03,.04):
                    n=0;d=0
                    for o,q in zip(O,sd):
                        k,tk=events(P,T0+dt,o.t[0],o.t[-1]); X=np.zeros(len(o.t))
                        for a in tk:
                            i0,i1=np.searchsorted(o.t,[a-T/2-EXPO,a+T/2+EXPO])
                            if i1>i0: X[i0:i1]+=trap(o.t[i0:i1],a,T,f)
                        g=o.Q.T@X; n-=(X@o.r)/q**2; d+=(X@X-g@g)/q**2
                    if n>0 and d>0: best.append((n/np.sqrt(d),T*24,f,dt,n/d))
        if not best: print('   shape',nm,'none'); continue
        best.sort(reverse=True); b=best[0]; k=[x for x in best if x[0]**2>b[0]**2-1]; v=max(x for x in best if x[2]==0); bx=max(x for x in best if x[2]==.95)
        one=[]
        for a in ev:
            z=(-9,)
            for h in (.8,1.2,1.6,2.1,2.7,3.4,4.3,5.4,6.8,8.5,10.5,13.):
                l=S.ses(nm,a[0],h/24,cut,sigs,sigs+list(cut),.01)
                if l is None: continue
                j=np.where(np.abs(l.tc-a[2])<=.05)[0]
                if len(j): i=j[np.argmax(l.z[j])]; z=max(z,(float(l.z[i]),h,float(l.tc[i]-a[2]),float(-l.N[i]/l.D[i]) if l.ok[i] else np.nan))
            one.append(z)
        print(f"   shape {nm:7s}: total length {b[1]:.1f} h ({min(x[1] for x in k):.1f}-{max(x[1] for x in k):.1f}), flat part {b[2]:.2f} ({min(x[2] for x in k):.2f}-{max(x[2] for x in k):.2f}), depth {f0(b[4])}, z {b[0]:.1f}; V-shape {v[0]:.1f}, box {bx[0]:.1f}"+(' | single dips (strength, length, shift, depth): '+' '.join(f"[{a[2]:.2f}: {z[0]:.1f}, {z[1]:.1f} h, {z[2]*24:+.1f} h, {f0(z[3])}]" for a,z in zip(ev,one) if len(z)>3) if len(ev)<9 else ''),flush=True)
