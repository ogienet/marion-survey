"""list D: every shorter clock that also makes both dips (spacing divided by 2, 3, ... 60): mean depth at all the OTHER turns, against zero and against the depth of the two dips; my curve and K2SFF.  For 904 also my quieter curve."""
from twod import *
for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
    e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; td=[b[2] for b in R['dips']] if no!=904 else [3268.368,3313.313]; P0=td[1]-td[0]; L={nm:[] for nm in ('PLD','K2SFF')}
    for c in sorted(set(cl)):
        C,Q,own,S,E=curves(e,c,ts=[t for t,x in zip(td,cl) if x==c])
        for nm in L: l=C[nm](H); z,s,ok=strength(l,[t for t,x in zip(td,cl) if x==c]); L[nm].append((l,z))
    if no==904:
        b=pickle.load(open(B+'out/d904best.pkl','rb')); q=b[9]; l=pld.mkb(q.t,q.y,q.A,q.pen,q.good,H/24,'x'); z,s,ok=strength(l,td); L['quiet own']=[(l,z)]
    def meas(nm,t):
        for l,z in L[nm]:
            i=int(round((t-l.tc[0])/l.step))
            if 0<=i<len(z) and np.isfinite(z[i]) and z[i]: d=-l.N[i]/l.D[i]; return d,abs(d/z[i])
        return None
    dep={nm:[meas(nm,t) for t in td] for nm in L}; print(f"#{no} spacing {P0:.3f} d, length {H} h; depth of the two dips "+'; '.join(f"{nm} "+' '.join(f'{a[0]*1e6:.0f}+-{a[1]*1e6:.0f}' for a in v if a) for nm,v in dep.items())); out=[]
    for n in range(2,81):
        P=P0/n
        if P<.5: break
        s=f"   /{n} = {P:.3f} d:"; keep=False
        for nm in L:
            x=[]
            for k in range(-200,300):
                t=td[0]+k*P
                if min(abs(t-a) for a in td)<.15 or t<2500: continue
                m=meas(nm,t)
                if m: x.append(m)
            if not x: s+=f" {nm} no other turn has data;"; keep=True; continue
            W=np.array([1/a[1]**2 for a in x]); D_=np.array([a[0] for a in x]); d=(D_*W).sum()/W.sum(); er=1/np.sqrt(W.sum()); w2=[1/a[1]**2 for a in dep[nm] if a]; d0=sum(a[0]*b for a,b in zip([a for a in dep[nm] if a],w2))/sum(w2); s+=f" {nm} {len(x)} other turns {d*1e6:.0f}+-{er*1e6:.0f} ({d/er:+.1f}s from zero, {(d-d0)/np.hypot(er,1/np.sqrt(sum(w2))):+.1f} from the dips);"
            if n<=4 or (d/er>3 and (d-d0)/np.hypot(er,1/np.sqrt(sum(w2)))>-4): keep=True
        if keep: print(s)
