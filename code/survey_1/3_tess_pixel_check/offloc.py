# second, stricter look at NASA's own light curves: each predicted dip is measured against a curve fitted to the hours around it; the same measurement at all other clock times gives the error
import sys,os,numpy as np,offlc as O,warnings; warnings.filterwarnings('ignore')
def prep(tic,sig,kinds=('SPOC','TESS-SPOC','QLP'),bin_min=10.):
    best={}
    for d in O.mast(tic):
        x=O.uri(d,tic)
        if x: best.setdefault(x[0],{})[x[1]]=x[2]
    D={}
    for kind in kinds:
        for s,u in sorted(best.get(kind,{}).items()):
            f=O.get(u)
            if not f: continue
            try: t,fl=O.read(kind,f)
            except Exception: continue
            if len(t)<100: continue
            inn=np.zeros(len(t),bool)
            for nm,P,T0,dh in sig: inn|=np.abs((t-T0+P/2)%P-P/2)<.6*dh/24+.01
            y=O.flat(t,fl,inn); y,F=O.whiten(t,y,inn); g=np.isfinite(y); t,y=t[g],y[g]
            if len(t)<100: continue
            dt=np.median(np.diff(t))
            if dt*1440<bin_min*.7:      # average short exposures to 10 minutes
                b=np.floor((t-t[0])/(bin_min/1440)).astype(int); u_,i=np.unique(b,return_inverse=True); 
                # clip single flares first
                m0=np.bincount(i,y)/np.bincount(i); r=y-m0[i]; sd=1.4826*np.median(np.abs(r)); k=np.abs(r)<4*sd; c=np.bincount(i[k],minlength=len(u_)); ok=c>0; t=(np.bincount(i[k],t[k],minlength=len(u_))[ok]/c[ok]); y=(np.bincount(i[k],y[k],minlength=len(u_))[ok]/c[ok]); dt=bin_min/1440
            sd=1.4826*np.median(np.abs(np.diff(y)))/2**.5; k=(y<1+4*sd)&(y>1-.05); D[(kind,s)]=(t[k],y[k],dt)
    return D
def meas(t,y,dt,P,T0,dh,half=3.2,deg=2):
    """weighted mean depth over all events of one clock; each event against its own polynomial"""
    h=dh/48; ks=np.arange(np.ceil((t[0]-T0)/P),np.floor((t[-1]-T0)/P)+1); o=[]
    for k in ks:
        c=T0+k*P; i0,i1=np.searchsorted(t,[c-h-half/24,c+h+half/24]); x=t[i0:i1]-c; v=y[i0:i1]; a=np.abs(x)
        inn=a<h*.92+.1*dt; out=a>h*1.05+.5*dt
        if inn.sum()<max(1,.6*2*h*.92/dt) or (out&(x<0)).sum()<.45*half/24/dt or (out&(x>0)).sum()<.45*half/24/dt: continue
        w=out.copy()
        for _ in range(3):
            c_=np.polyfit(x[w],v[w],deg); r=v-np.polyval(c_,x); s=1.4826*np.median(np.abs(r[w]))+1e-9; w2=out&(np.abs(r)<3.2*s)
            if w2.sum()<deg+3 or (w2==w).all(): break
            w=w2
        o.append((c,-np.mean(r[inn]),s,inn.sum()))
    return o
def scan(tic,sig,D=None,kinds=('SPOC','TESS-SPOC','QLP'),half=3.2,deg=2,verbose=True):
    D=D or prep(tic,sig,kinds); res=[]
    for nm,P,T0,dh in sig:
        for kind in kinds:
            K=[k for k in D if k[0]==kind]
            if not K: continue
            def one(T):
                A=[]
                for k in K:
                    t,y,dt=D[k]
                    for c,d,s,n in meas(t,y,dt,P,T,dh,half,deg):
                        # leave out events that touch another planet's dip
                        if any(abs((c-T2+P2/2)%P2-P2/2)<(dh+d2)/48+.02 for n2,P2,T2,d2 in sig if not(n2==nm and abs(T-T0)<1e-6)): continue
                        A.append((d,s,k[1],c))
                if not A: return np.nan,0,A
                d=np.array([a[0] for a in A]); s=np.array([a[1] for a in A]); s=np.maximum(s,np.median(s)*.7); w=1/s**2; m=np.average(d,weights=w)
                if len(d)>5: e=1.4826*np.median(np.abs(d-np.median(d)))+1e-9; g=np.abs(d-m)<4*max(e,np.median(s)); m=np.average(d[g],weights=w[g])
                return m,len(d),A
            d0,n0,A0=one(T0); step=dh/24*.8; sh=np.arange(1.3*dh/24,P-1.3*dh/24,step); 
            if len(sh)>140: sh=sh[np.linspace(0,len(sh)-1,140).astype(int)]
            C=[one(T0+q)[:2] for q in sh]; c=np.array([a for a,n in C if n>=.5*n0 and a==a]); 
            if n0==0 or len(c)<8: print(f'  {nm} {P:.5f} {kind}: {n0} dips, too few to judge'); continue
            e=1.4826*np.median(np.abs(c-np.median(c))); e=max(e,c.std()*.9); z=(d0-np.median(c))/e; by={}
            for d,s,q,_ in A0: by.setdefault(q,[]).append(d)
            if verbose: print(f'  {nm} P {P:.5f} {kind}: {n0} dips, depth {d0*1e6:.0f}+-{e*1e6:.0f} ppm = {z:.1f} sigma; deepest of {len(c)} other clock times {c.max()*1e6:.0f} | '+' '.join(f'S{q}:{np.mean(v)*1e6:.0f}({len(v)})' for q,v in sorted(by.items()))[:330],flush=True)
            res.append((tic,nm,P,kind,n0,d0*1e6,e*1e6,z,c.max()*1e6,len(c)))
    return res,D
if __name__=='__main__':
    print('TIC 189017508'); scan(189017508,[('b',2.729137,4262.8112,1.0),('c',5.674564,4266.8445,1.33)])
    print('TIC 42515308'); scan(42515308,[('b',4.868469,3498.9305,1.33),('c',6.519823,3501.7553,1.33)])
    print('TIC 408128462'); scan(408128462,[('b',1.586618,3934.2476,.67),('c',5.021474,3935.324,.6)])
