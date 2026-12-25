# Marion Survey K2 lane: wrapper round k2c.so
import ctypes,numpy as np,os
W='/home/claude/marion/k2/'
L=ctypes.CDLL(W+'code/k2c.so'); fp=ctypes.POINTER(ctypes.c_float); dp=ctypes.POINTER(ctypes.c_double); ip=ctypes.POINTER(ctypes.c_int); up=ctypes.POINTER(ctypes.c_ubyte)
cf,cd,ci=ctypes.c_float,ctypes.c_double,ctypes.c_int
L.clean.argtypes=[ci,fp,up,cf,cf,cf,cf,fp,fp,fp]
L.search.argtypes=[ci,dp,fp,fp,cd,cd,cd,cd,cd,cd,cd,ci,fp,ci,fp,fp,ci,fp,dp,dp,fp,fp,ctypes.POINTER(ctypes.c_long)]
L.ses.argtypes=[ci,dp,fp,fp,cf,cf,fp]; L.ses.restype=cf
L.events.argtypes=[ci,dp,fp,fp,cd,cd,cf,cf,ci,ip,dp,dp,ip]
L.refine.argtypes=[ci,dp,fp,fp,ci,dp,ci,dp,cf,cf,fp]
DT=0.0204335981; EXP=0.0204335981; REARTH=0.0091577
def P_(a,t): return a.ctypes.data_as(t)
def rho_R1(R,M,k=0.06): return R*(1+k)/(4.2083*M**(1/3.))
def T14(P,R1): return P/np.pi*np.arcsin(np.minimum(1,R1*P**(-2/3.)))
def clean(y,ok,kmin,dt=DT,edge=0.05,gapd=0.6):
    n=len(y); y=np.ascontiguousarray(y,'f4'); o=np.ascontiguousarray(ok,'u1'); r=np.zeros(n,'f4'); w=np.zeros(n,'f4'); info=np.zeros(6,'f4')
    rc=L.clean(n,P_(y,fp),P_(o,up),dt,kmin,edge,gapd,P_(r,fp),P_(w,fp),P_(info,fp)); return rc,r,w,info
class LCurve:
    """one flattened series (possibly several campaigns): t (BJD-2454833), r, w"""
    def __init__(s,t,r,w,R,M,dmax_re=3.0,clipdeep=True,exp=EXP):
        g=(w>0)&np.isfinite(t)&np.isfinite(r); t=t[g];r=r[g].astype('f8');w=w[g].astype('f8'); o=np.argsort(t); t,r,w=t[o],r[o],w[o]
        s.R,s.M=R,M; s.R1=rho_R1(R,M); s.exp=exp; D=(dmax_re*REARTH/R)**2; sg=1/np.sqrt(w)
        if clipdeep:
            bad=r<-(D+4*sg); r=r[~bad];t=t[~bad];w=w[~bad]; s.nclip=int(bad.sum())
        r=r-np.sum(r*w)/w.sum(); s.tref=np.floor(t[0]); s.t=np.ascontiguousarray(t-s.tref,'f8'); s.r=r; s.w=w; s.num=np.ascontiguousarray(r*w,'f4'); s.den=np.ascontiguousarray(w,'f4'); s.n=len(t); s.Tb=max(t[-1]-t[0],20.)
        s.rd=np.geomspace(0.015,0.25,10).astype('f4'); s.rv=np.ones(10,'f4'); b=np.zeros(s.n,'f4')
        for i,d in enumerate(s.rd): s.rv[i]=max(1.0,L.ses(s.n,P_(s.t,dp),P_(s.num,fp),P_(s.den,fp),float(d),exp,P_(b,fp)))
    def rn(s,d): return float(np.interp(np.log(d),np.log(s.rd),s.rv))
    def search(s,pmin=0.4,pmax=40.,eps=0.3,ngrp=1500,fd=(0.5,0.75,1.05)):
        fd=np.array(fd,'f4'); gS=np.zeros(ngrp,'f4');gP=np.zeros(ngrp);gT=np.zeros(ngrp);gW=np.zeros(ngrp,'f4');gD=np.zeros(ngrp,'f4');n=ctypes.c_long()
        L.search(s.n,P_(s.t,dp),P_(s.num,fp),P_(s.den,fp),pmin,pmax,s.R1,eps,s.Tb,s.exp,s.exp/3,len(fd),P_(fd,fp),len(s.rd),P_(s.rd,fp),P_(s.rv,fp),ngrp,P_(gS,fp),P_(gP,dp),P_(gT,dp),P_(gW,fp),P_(gD,fp),ctypes.byref(n)); s.nper=n.value; return gS,gP,gT,gW,gD
    def events(s,P,T0,du):
        m=20000; c=np.zeros(m,'i4');N=np.zeros(m);D=np.zeros(m);k=np.zeros(m,'i4'); n=L.events(s.n,P_(s.t,dp),P_(s.num,fp),P_(s.den,fp),P,T0,du,s.exp,m,P_(c,ip),P_(N,dp),P_(D,dp),P_(k,ip)); return c[:n],N[:n],D[:n],k[:n]
    def refine(s,P,T0,du,nit=2,durs=(0.7,1.0,1.4)):
        best=(0,P,T0,du); dP=0.6*(du+0.01)*P/s.Tb
        for it in range(nit+1):
            for d in (best[3]*np.array(durs) if it else [du]):
                d=float(np.clip(d,0.01,0.35)); Pg=np.ascontiguousarray(best[1]+np.linspace(-1.5,1.5,21)*dP/(3**it)); Tg=np.ascontiguousarray(best[2]+np.linspace(-0.7,0.7,15)*(du+0.01)/(2.2**it)); o=np.zeros(len(Pg)*len(Tg),'f4')
                L.refine(s.n,P_(s.t,dp),P_(s.num,fp),P_(s.den,fp),len(Pg),P_(Pg,dp),len(Tg),P_(Tg,dp),d,s.exp,P_(o,fp)); o=o/s.rn(d); j=o.argmax()
                if o[j]>best[0]: best=(float(o[j]),float(Pg[j//len(Tg)]),float(Tg[j%len(Tg)]),d)
        return best
    def stats(s,P,T0,du):
        c,N,D,k=s.events(P,T0,du); 
        if not len(D): return None
        rn=s.rn(du); N0,D0=N.sum(),D.sum(); q=np.quantile(D,0.8); g=D>0.3*q; dep=-N0/D0; es=-N/np.sqrt(D)/rn; S=-N0/np.sqrt(D0)/rn; nt=int(g.sum()); chi=float(np.sum((-N[g]/D[g]-dep)**2*D[g])/rn**2/max(nt-1,1))
        chf=float(np.sum((-N[g]/D[g]-dep)**2/(rn**2/D[g]+(0.15*dep)**2))/max(nt-1,1)); j=np.argmax(es); S1=-(N0-N[j])/np.sqrt(max(D0-D[j],1e-30))/rn
        def sub(m): return (-N[m].sum()/D[m].sum(), rn/np.sqrt(D[m].sum())) if D[m].sum()>0 else (np.nan,np.nan)
        o,eo=sub(c%2==1); e,ee=sub(c%2==0); oe=abs(o-e)/np.hypot(eo,ee) if np.isfinite(o) and np.isfinite(e) else np.nan
        c2,N2,D2,_=s.events(P,T0+P/2,du); S2=-N2.sum()/np.sqrt(D2.sum())/rn if len(D2) and D2.sum()>0 else 0
        return dict(S=float(S),depth=float(dep),edep=float(rn/np.sqrt(D0)),ntr=nt,npos=int((es[g]>0.0).sum()),chi=chi,chf=chf,S1=float(S1),smax=float(es.max()),fmax=float(es.max()**2/np.sum(es**2)),oe=float(oe),S2=float(S2))
    def mask(s,P,T0,du):
        ph=(s.t-T0+P/2)%P-P/2; m=np.abs(ph)<0.65*du+0.6*s.exp; s.num[m]=0; s.den[m]=0
def peaks(gS,gP,n=12,sep=0.006,smin=0):
    o=np.argsort(-gS); out=[]
    for i in o:
        if gS[i]<=smin: break
        if all(abs(np.log(gP[i]/gP[j]))>sep for j in out): out.append(i)
        if len(out)>=n: break
    return out
L.ffa_search.argtypes=[ci,fp,fp,cd,cd,cd,cd,cd,ci,fp,ci,fp,fp,ci,cd,cd,cf,fp,dp,dp,fp,fp,ctypes.POINTER(ctypes.c_long)]
def ffa(s,pmin=0.4,pmax=60.,ngrp=3000,fd=(0.5,0.75,1.05),mincov=0.25,ban=((0.4,2.0,10.),(2.0,8.0,14.7),(8.0,60.,19.6))):
    """fast folding search of an LCurve; ban: (Plo,Phi,bin minutes)"""
    fd=np.array(fd,'f4'); gS=np.zeros(ngrp,'f4');gP=np.zeros(ngrp);gT=np.zeros(ngrp);gW=np.zeros(ngrp,'f4');gD=np.zeros(ngrp,'f4');n=ctypes.c_long(); nt=0
    for a,b,mn in ban:
        a=max(a,pmin); b=min(b,pmax)
        if b<=a: continue
        dt=mn/1440.; i=(s.t/dt).astype(int); N=int(i.max())+1; num=np.bincount(i,s.num,N).astype('f4'); den=np.bincount(i,s.den,N).astype('f4')
        L.ffa_search(N,P_(num,fp),P_(den,fp),dt,a,b,s.R1,s.exp,len(fd),P_(fd,fp),len(s.rd),P_(s.rd,fp),P_(s.rv,fp),ngrp,pmin,pmax,mincov,P_(gS,fp),P_(gP,dp),P_(gT,dp),P_(gW,fp),P_(gD,fp),ctypes.byref(n)); nt+=n.value
    s.nper=nt; return np.sqrt(gS),gP,gT,gW,gD
