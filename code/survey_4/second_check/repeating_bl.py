"""blind look at every star, campaign by campaign: strongest short clocks (1-25 d) and strongest single dips / brightenings, the listed dips NOT cut; to find unlisted deeper signals"""
from vl import *
want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
def nm_(t,sigs):
    for i,(P,T0,d) in enumerate(sigs):
        if abs((t-T0+P/2)%P-P/2)<d/2+.08: return f'*L{i+1}'
    return ''
for e in want:
    S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; cut=extra(e); print(f"== {e} Kp {S.CV[S.cs[0]]['meta']['kp']} lines {[(x.no,x.period_d,x.t0_bkjd,x.dur_h) for x in lines(e)]} cut {cut}")
    for c in S.cs:
        s=f"  C{c}: rms(8d) {S.CV[c]['meta']['rms8']*1e6:.0f} LS {[ (float(a),float(b)) for a,b in S.CV[c]['meta']['ls'][:2]]}"
        for nm in ('PLD','K2SFF'):
            best=[]
            for h in (1.5,3.0,6.0):
                l=S.ses(nm,c,h/24,cut,sigs,sigs+cut,.01)
                if l is None: continue
                Ps,z1,z2,p1,p2=scan([l],h/24,max(.6,3*h/24),25.,3,1); u=z1.copy()
                for _ in range(2): j=int(np.argmax(u)); best.append((float(u[j]),float(Ps[j]),float(p1[j]),h)); u[np.abs(Ps/Ps[j]-1)<.02]=0
                j=int(np.argmax(z2)); best.append((-float(z2[j]),float(Ps[j]),float(p2[j]),h))
            d=sorted([b for b in best if b[0]>0],reverse=True); keep=[]
            for b in d:
                if all(abs(b[1]/k[1]-1)>.02 for k in keep): keep.append(b)
            a=min(best); s+=f"\n     {nm:6s} clocks "+' '.join(f"z{b[0]:.1f}@P{b[1]:.3f},T{b[2]:.2f},{b[3]}h{nm_(b[2],sigs)}" for b in keep[:3])+f" ; brightening z{-a[0]:.1f}@P{a[1]:.3f}"
            ev=[]
            for h in (1.0,1.6,2.5,4.0,6.5,10.0):
                l=S.ses(nm,c,h/24,cut,sigs,sigs+cut,.01)
                for sg in (1,-1):
                    u=(l.z*sg).copy()
                    for _ in range(4):
                        j=int(np.argmax(u)); 
                        if u[j]<4.3: break
                        ev.append((sg,float(u[j]),float(l.tc[j]),h,float(-l.N[j]/l.D[j]))); u[np.abs(l.tc-l.tc[j])<.4]=0
            for sg,nmx in ((1,'single dips'),(-1,'single brightenings')):
                v=sorted([x for x in ev if x[0]==sg],key=lambda x:-x[1]); k=[]
                for x in v:
                    if all(abs(x[2]-y[2])>.4 for y in k): k.append(x)
                s+=f" ; {nmx} "+' '.join(f"{x[2]:.2f}({x[3]}h,{x[4]*1e6:.0f}ppm,z{x[1]:.1f}{nm_(x[2],sigs)})" for x in k[:4])
        print(s,flush=True)
