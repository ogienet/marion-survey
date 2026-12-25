"""each listed dip by itself, in five curves; errors from the same box at all other times of the campaign; other dips of the star; shape tests"""
from curves import *
sys.modules['__main__'].Cv=Cv
CV_=('PLD','ROLL','EVE','SFF','SFF1')
def f0(x): return 'nan' if x is None or not np.isfinite(x) else f'{x*1e6:.0f}'
class S1: pass
def scanit(q,dur,D,step=0.01,extra=None):
    """N,D of the box at all times; sd of the normalised depth away from all listed dips (4 sigma clipped), whole campaign and near"""
    g=q.good
    if extra: g=g&~near(q.t,extra,0.03)
    k=(id(q),len(extra or []))
    if not hasattr(q,'_b') or q._b[0]!=k: Q=bmat(q.A[g],q.pen); r=q.y[g]-Q@(Q.T@q.y[g]); q._b=(k,Q,r,g)
    _,Q,r,g=q._b; o=S1(); o.tc=np.arange(q.t[0]-0.05,q.t[-1]+0.05,step); o.N,o.D=ses(q.t[g],r,Q,dur,o.tc); o.full=full(dur); o.ok=o.D>0.35*o.full; o.z=np.where(o.ok,-o.N/np.sqrt(np.maximum(o.D,1e-12)),0.); m=o.ok&~near(o.tc,D+(extra or []),dur/2+.04); v=o.z[m]
    for _ in range(8): sd=np.std(v); v=v[np.abs(v-np.mean(v))<4*sd]
    o.sd=float(np.std(v)); o.m=m; o.step=step; o.t=q.t[g]; o.Q=Q; o.r=r; o.dur=dur; return o
def at(o,x):
    i=int(np.clip(round((x-o.tc[0])/o.step),0,len(o.tc)-1)); return i
def loc(o,x,w=8.):
    v=o.z[o.m&(np.abs(o.tc-x)<w)]
    if len(v)<100: return o.sd
    for _ in range(5): sd=np.std(v); v=v[np.abs(v-np.mean(v))<4*sd]
    return float(np.std(v))
def tpl(t,tc,T,fin):
    """trapezoid of total length T, share fin of T in the way in (and the same out), averaged over the exposure"""
    s=np.zeros(len(t)); ti=max(fin*T,1e-4)
    for a in np.linspace(-EXPO/2,EXPO/2,7): u=np.abs(t+a-tc); s+=np.clip((T/2-u)/ti,0,1)
    return s/7
def fit(o,X):
    """joint fit of one or more templates with everything else: amplitudes (positive = dimming), covariance (units of sd^2), gain in chi2"""
    X=np.atleast_2d(np.array(X)).T; P=X-o.Q@(o.Q.T@X); H=X.T@P; v=-(X.T@o.r); a=np.linalg.lstsq(H,v,rcond=None)[0]; C=np.linalg.pinv(H)*o.sd**2; return a,C,float(a@v)/o.sd**2
def otherdips(q,dur,D,zmin,facs=(0.6,0.8,1.0,1.3,1.7)):
    L=[]
    for f in facs:
        o=scanit(q,dur*f,D); z=o.z/o.sd; m=o.m
        while True:
            j=int(np.argmax(np.where(m,z,-9))); 
            if not m[j] or z[j]<zmin: break
            L.append((float(z[j]),float(o.tc[j]),float(-o.N[j]/o.D[j]),f)); m=m&(np.abs(o.tc-o.tc[j])>dur)
    L.sort(reverse=True); K=[]
    for a in L:
        if all(abs(a[1]-b[1])>1.0*dur for b in K): K.append(a)
    return K
def shape(o,x,dur,q):
    s={}; t=o.t; zz=(dur/2)
    base=fit(o,[tpl(t,x,dur,0.02)]); s['box']=(base[0][0],np.sqrt(base[1][0,0]),base[2])
    best=None
    for T in dur*np.array([0.35,0.5,0.65,0.8,1.0,1.2,1.4,1.7,2.0,2.5]):
        for d in np.arange(-0.4,0.41,0.1)*dur:
            for fi in (0.02,0.15,0.3,0.5):
                a,C,g=fit(o,[tpl(t,x+d,T,fi)])
                if a[0]>0 and (best is None or g>best[0]): best=(g,T,d,fi,a[0],np.sqrt(C[0,0]))
    s['trap']=best
    # jump: a step at any time within 1.2 dur
    b=None
    for d in np.arange(-1.2,1.21,0.05)*dur:
        a,C,g=fit(o,[(t>x+d).astype(float)]); 
        if b is None or g>b[0]: b=(g,d,a[0])
    s['step']=b
    # slope change / ramp: linear ramp inside the window
    b=None
    for d in np.arange(-0.6,0.61,0.2)*dur:
        for w in (0.7,1.,1.5):
            u=np.clip((t-(x+d-w*dur/2))/(w*dur),0,1); r=np.where((u>0)&(u<1),u,0); r2=np.where((u>0)&(u<1),1-u,0)
            for v,nm in ((r,'saw up'),(r2,'saw down')):
                a,C,g=fit(o,[v])
                if a[0]>0 and (b is None or g>b[0]): b=(g,d,nm)
    s['saw']=b
    a,C,g=fit(o,[tpl(t,x-dur/4,dur/2,0.02),tpl(t,x+dur/4,dur/2,0.02)]); s['half']=(a[0],np.sqrt(C[0,0]),a[1],np.sqrt(C[1,1]),abs(a[0]-a[1])/np.sqrt(C[0,0]+C[1,1]-2*C[0,1]))
    # one point: strongest single exposure explains how much?  and what is left without it
    ins=np.where(np.abs(t-x)<dur/2+EXPO/2)[0]; b=(0,0); w=None
    for j in ins:
        e=np.zeros(len(t)); e[j]=1; a1,C1,g1=fit(o,[e]); 
        if g1>b[0] and a1[0]>0: b=(g1,t[j])
        a2,C2,g2=fit(o,[tpl(t,x,dur,0.02),e]); z2=a2[0]/np.sqrt(C2[0,0]); w=(z2,a2[0]) if w is None or z2<w[0] else w
    s['one']=b; s['wo1']=w
    a,C,g=fit(o,[tpl(t,x-dur,dur,0.02),tpl(t,x,dur,0.02),tpl(t,x+dur,dur,0.02)]); s['side']=(a[0]/np.sqrt(C[0,0]),a[1]/np.sqrt(C[1,1]),a[2]/np.sqrt(C[2,2]),a[0],a[1],a[2])
    return s
def run(i,verbose=True):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e); out=dict(id=i,e=l.e,dur=l.dur,per={}); txt=[f"## {i} EPIC {l.e} Kp {list(R.values())[0]['meta']['kp']:.2f} length {l.dur*24:.1f} h"]
    ZZ=[]
    for x in l.tt:
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; res={}
        for k in CV_:
            if k not in R[c]: continue
            q=R[c][k]; o=scanit(q,l.dur,D); j=at(o,x); 
            if not o.D[j]>(0.08 if k in('PLD','ROLL') else 0.2)*o.full: res[k]=None; continue
            sl=loc(o,x); w=np.arange(len(o.tc))[np.abs(o.tc-x)<=min(0.25*l.dur,0.08)+1e-9]; jb=w[np.argmax(o.z[w])]; 
            v=o.z[o.m]/o.sd; res[k]=dict(d=float(-o.N[j]/o.D[j]),e=float(o.sd/np.sqrt(o.D[j])),z=float(o.z[j]/o.sd),zl=float(o.z[j]/sl),fr=float(o.D[j]/o.full),dt=float(o.tc[jb]-x),zb=float(o.z[jb]/o.sd),db=float(-o.N[jb]/o.D[jb]),above=float((v>=o.z[j]/o.sd).mean()),o=o)
        out['per'][x]=(c,res); q=R[c]['PLD']
        if res['PLD'] is None: txt.append(f' C{c} {x:.2f}: no light in the own curve'); continue
        o=res['PLD']['o']; s=shape(o,x,l.dur,q); out['per'][x]=(c,res,s); thr=q.thr; near_=thr[np.abs(thr-x)<l.dur*0.5+0.25]; gr=np.split(near_,np.where(np.diff(near_)>0.05)[0]+1) if len(near_) else []
        txt.append(f" C{c} {x:.2f}: "+' | '.join(f"{k} {f0(v['d'])}+-{f0(v['e'])} z{v['z']:.1f} (near {v['zl']:.1f}, best {v['zb']:.1f} at {v['dt']*24:+.1f}h)" if v else f'{k} no data' for k,v in res.items()))
        t=s['trap']; txt.append(f"     shape PLD: box chi2 {s['box'][2]:.0f}; trapezoid {t[0]:.0f} (T {t[1]*24:.1f} h, shift {t[2]*24:+.1f} h, ingress {t[3]:.2f}, depth {f0(t[4])}+-{f0(t[5])}); step {s['step'][0]:.0f} (at {s['step'][1]*24:+.1f} h); saw {s['saw'][0]:.0f} {s['saw'][2]}; halves {f0(s['half'][0])}+-{f0(s['half'][1])} / {f0(s['half'][2])}+-{f0(s['half'][3])} differ {s['half'][4]:.1f}s; strongest point {s['one'][0]:.0f}, without worst point z {s['wo1'][0]:.1f}; before/in/after z {s['side'][0]:+.1f}/{s['side'][1]:+.1f}/{s['side'][2]:+.1f}; thrusters at "+' '.join(f"{(a.mean()-x)*24:+.1f}h" for a in gr))
        ZZ.append(res['PLD']['z'])
    if not ZZ: ZZ=[4.]
    zm=max(3.5,0.8*min(ZZ)); out['others']={}
    for c in l.camps:
        K=otherdips(R[c]['PLD'],l.dur,D,zm); conf=[]
        for (z,tc,d,f) in K:
            zz=[]
            for k in ('ROLL','EVE','SFF'):
                if k in R[c]: o=scanit(R[c][k],l.dur*f,D); w=np.abs(o.tc-tc)<0.25*l.dur+.02; zz.append(float((o.z[w]/o.sd).max()) if w.any() else np.nan)
            conf.append((z,tc,d,f,zz))
        out['others'][c]=conf
        txt.append(f"     other dips in C{c} with z>={zm:.1f} (PLD; same place in ROLL/EVE/SFF): {len(conf)} "+' '.join(f"[{tc:.2f} {f0(d)} T{f*l.dur*24:.1f}h z{z:.1f}: {'/'.join(f'{a:.1f}' for a in zz)}]" for z,tc,d,f,zz in conf[:9]))
    for k in ('PLD','EVE','SFF'):
        v=[p[1].get(k) for p in out['per'].values()]
        if all(v):
            d=np.array([a['d'] for a in v]); e=np.array([a['e'] for a in v]); w=1/e**2; m=(d*w).sum()/w.sum(); txt.append(f"     {k}: together {f0(m)}+-{f0(w.sum()**-.5)} z {m*w.sum()**.5:.1f}, differ chi2 {(((d-m)/e)**2).sum():.1f}/{len(d)-1}")
            out['tog_'+k]=(float(m),float(w.sum()**-.5))
    print('\n'.join(txt),flush=True)
    for p in out['per'].values():
        for v in p[1].values():
            if v: v.pop('o')
    pickle.dump(out,open(f'{B}out/meas_{i}.pkl','wb')); return out
if __name__=='__main__':
    for i in [int(x) for x in sys.argv[1:]] or [l.id for l in LINES]:
        try: run(i)
        except Exception as ex:
            import traceback; traceback.print_exc()
