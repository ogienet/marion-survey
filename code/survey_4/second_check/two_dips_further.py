"""all other dips of the stars whose lines look real: own PLD curve (without the cut of very deep points), confirmed in EVEREST and K2SFF; box lengths from 1.5 h to twice the listed length"""
from meas import *
def reclip(q):
    """same correction, but deep runs of points stay in"""
    f=q.y-0; return q
def go(i,zmin=4.5):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e); lens=[h/24 for h in (1.5,2.0,2.7,3.6,4.8,6.4,8.5,11.,14.,19.) if h/24<=max(2.2*l.dur,0.25)]
    for c in l.camps:
        # put back points that were cut only because they are very deep and have deep neighbours
        for k in ('PLD','ROLL','EVE','SFF'):
            if k not in R[c]: continue
            q=R[c][k]; from see import flat; f=flat(q); low=(f<-6*q.sg); run_=low&(np.r_[False,low[:-1]]|np.r_[low[1:],False]); q.good=q.good|run_
            if run_.any(): q._b=(None,)
        q=R[c]['PLD']; K=otherdips_l(q,lens,D,zmin); out=[]
        for z,tc,d,T in K:
            zz=[]
            for k in ('ROLL','EVE','SFF'):
                if k in R[c]:
                    o=scanit(R[c][k],T,D); w=np.abs(o.tc-tc)<0.25*T+.02; zz.append(float((o.z[w]/o.sd).max()) if w.any() else np.nan)
                else: zz.append(np.nan)
            out.append((z,tc,d,T,zz))
        good=[a for a in out if sum(np.nan_to_num(b)>3.5 for b in a[4])>=2]
        print(f"{i} {l.e} C{c}: {len(out)} other dips z>={zmin}, confirmed in two more curves {len(good)}: "+' '.join(f"[{tc:.2f} {f0(d)} ppm T{T*24:.1f}h z{z:.1f} ({'/'.join(f'{a:.1f}' for a in zz)})]" for z,tc,d,T,zz in sorted(good,key=lambda a:a[1])[:16])+' || only PLD: '+' '.join(f"{tc:.2f}({f0(d)},z{z:.1f})" for z,tc,d,T,zz in out if (z,tc,d,T,zz) not in good),flush=True)
def otherdips_l(q,lens,D,zmin):
    L=[]
    for T in lens:
        o=scanit(q,T,D); z=o.z/o.sd; m=o.ok&~near(o.tc,D,T/2+.04)
        while True:
            j=int(np.argmax(np.where(m,z,-9)))
            if not m[j] or z[j]<zmin: break
            L.append((float(z[j]),float(o.tc[j]),float(-o.N[j]/o.D[j]),T)); m=m&(np.abs(o.tc-o.tc[j])>T)
    L.sort(reverse=True); K=[]
    for a in L:
        if all(abs(a[1]-b[1])>0.7*max(a[3],b[3]) for b in K): K.append(a)
    return K
if __name__=='__main__':
    for i in [int(x) for x in sys.argv[1:]]:
        try: go(i)
        except Exception:
            import traceback; traceback.print_exc()
