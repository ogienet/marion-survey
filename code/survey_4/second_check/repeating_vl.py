"""evaluation tools: fast exact single-event sums, clocks, nulls"""
import numpy as np, json, os, pickle, sys, time
import lib, pld
from lib import B, LIST, EXPO, CAD, orth, events, camps, others
from analyse import in_dips
import numba as nb
RNG=np.random.default_rng(20261224)
NAMES=('PLD','ROLL','K2SFF','EVEREST')
class Curve: pass
sys.modules['__main__'].Curve=Curve
def load(e): return pickle.load(open(f'{B}out/CV_{e}.pkl','rb'))
def fses(t,r,Q,dur,step):
    """N(tc)=s.r , D(tc)=s.s-|Q's|^2 for a box of length dur (each exposure counted by the share inside), exact, by cumulative sums"""
    tc=np.arange(t[0]-0.05,t[-1]+0.05,step); st=t-EXPO/2; n=len(t)
    C=np.vstack([np.zeros(Q.shape[1]),np.cumsum(Q,0)]); R=np.r_[0,np.cumsum(r)]
    def at(x):
        i=np.searchsorted(st,x,side='right')-1; p=np.where(i>=0,np.clip((x-st[np.clip(i,0,n-1)])/EXPO,0,1),0.); i=np.clip(i,0,n-1); return i,p
    i0,p0=at(tc-dur/2); i1,p1=at(tc+dur/2)
    N=(R[i1]+p1*r[i1])-(R[i0]+p0*r[i0]); S1=(i1+p1)-(i0+p0); S2=S1-p0*(1-p0)-p1*(1-p1)
    D=np.empty(len(tc))
    for a in range(0,len(tc),4000):
        b=slice(a,a+4000); q=C[i1[b]]+p1[b][:,None]*Q[i1[b]]-C[i0[b]]-p0[b][:,None]*Q[i0[b]]; D[b]=S2[b]-(q*q).sum(1)
    return tc,N,D
_F={}
def full(dur):
    k=round(dur,5)
    if k not in _F:
        ph=np.linspace(0,CAD,20,endpoint=False); _F[k]=np.mean([(lib.tmpl(np.arange(-60,61)*CAD+p,0.,dur)**2).sum() for p in ph])
    return _F[k]
class SE: pass
def basis(q,g):
    if np.any(q.pen>0): return pld.bmat(q.A[g],q.pen)
    return orth(q.A[g])
def regood(q,sigs,w=0.05):
    """clipping was blind to the claims; inside listed dips a point is left out only if it stands alone (7 sigma from the median of its neighbours)"""
    m=in_dips(q.t,sigs,w); g=q.good.copy()
    A=q.A[g&~m]; M=A.T@A; M[np.diag_indices_from(M)]+=q.pen+1e-9*np.trace(M)/len(M); r=q.y-q.A@np.linalg.solve(M,A.T@q.y[g&~m]); v=r[g&~m]; sg=1.4826*np.median(np.abs(v-np.median(v)))
    for i in np.where(m&~g)[0]:
        a=[j for j in (i-2,i-1,i+1,i+2) if 0<=j<len(r) and abs(q.t[j]-q.t[i])<.06]; 
        if len(a)>=2 and abs(r[i]-np.median(r[a]))<7*sg: g[i]=True
    return g,r,sg
class Star:
    """all curves of a star, with masks for clocks to cut; keeps bases so that many lengths are cheap"""
    def __init__(s,e,CV=None): s.e=e; s.CV=CV or load(e); s.cs=sorted(s.CV); s.mem={}
    def prep(s,name,c,cut,sigs):
        k=(name,c,tuple(map(tuple,cut)))
        if k in s.mem: return s.mem[k]
        if name not in s.CV[c]: s.mem[k]=None; return None
        q=s.CV[c][name]; g,r,sg=regood(q,sigs)
        if len(cut): g=g&~in_dips(q.t,cut,.03)
        Q=basis(q,g); t=q.t[g]; y=q.y[g]; rr=y-Q@(Q.T@y); o=SE(); o.t=t; o.Q=Q; o.r=rr; o.y=y; o.clean=r; o.g=g; o.c=c; o.sg=sg; o.q=q; s.mem[k]=o; return o
    def ses(s,name,c,dur,cut,sigs,skip,step=0.005):
        o=s.prep(name,c,cut,sigs)
        if o is None: return None
        k=('S',name,c,round(dur,5),tuple(map(tuple,cut)),step)
        if k in s.mem: return s.mem[k]
        l=SE(); l.c=c; l.name=name; l.dur=dur; l.step=step; l.tc,l.N,l.D=fses(o.t,o.r,o.Q,dur,step); l.full=full(dur); l.o=o
        z=-l.N/np.sqrt(np.maximum(l.D,1e-12)); ok=(l.D>0.35*l.full); m=ok&~in_dips(l.tc,skip,0.04+dur/2); v=z[m]
        for _ in range(8): sd=np.std(v); v=v[np.abs(v-np.mean(v))<4*sd]
        l.sd=float(np.std(v)); l.ok=ok; l.z=np.where(ok,z/l.sd,0.); s.mem[k]=l; return l
def dipsat(L,P,T0,minfrac=.25):
    ev=[]
    for l in L:
        k,tk=events(P,T0,l.tc[0],l.tc[-1])
        for a,b in zip(k,tk):
            i=int(round((b-l.tc[0])/l.step)); i=min(max(i,0),len(l.tc)-1); fr=l.D[i]/l.full
            ev.append((l.c,int(a),float(b),float(-l.N[i]/l.D[i]) if fr>minfrac else np.nan,float(l.sd/np.sqrt(l.D[i])) if fr>minfrac else np.nan,float(max(fr,0))))
    return ev
@nb.njit(fastmath=True,cache=True)
def _cl(P,T,starts,ends,t0s,step,N,D,minD,out,n0):
    for j in range(len(P)):
        sn=0.;sd=0.;n=0
        for c in range(len(starts)):
            a=t0s[c]; m=ends[c]-starts[c]; k=np.ceil((a-T[j])/P[j]-1e-9); x=(T[j]+k*P[j]-a)/step; dx=P[j]/step
            while x<m-0.5:
                i=starts[c]+int(x+0.5)
                if D[i]>minD[c]: sn+=N[i]; sd+=D[i]; n+=1
                x+=dx
        out[j,0]=-sn/sd if sd>0 else np.nan; out[j,1]=1/np.sqrt(sd) if sd>0 else np.nan; n0[j]=n
def packl(L,minfrac=.25):
    st=[];en=[];t0=[];N=[];D=[];md=[];p=0
    for l in L: n=len(l.tc); st.append(p); en.append(p+n); p+=n; t0.append(l.tc[0]); N.append(l.N/l.sd**2); D.append(l.D/l.sd**2); md.append(minfrac*l.full/l.sd**2)
    return np.array(st),np.array(en),np.array(t0),float(L[0].step),np.concatenate(N),np.concatenate(D),np.array(md)
def clocks(pk,P,T):
    P=np.ascontiguousarray(np.broadcast_to(np.asarray(P,float),np.shape(T)).ravel()); T=np.ascontiguousarray(np.asarray(T,float).ravel()); o=np.empty((len(P),2)); n=np.zeros(len(P),np.int64); _cl(P,T,pk[0],pk[1],pk[2],pk[3],pk[4],pk[5],pk[6],o,n); return o[:,0],o[:,1],n
def span(L): return L[0].tc[0],L[-1].tc[-1]
def grid(P,T0,L,w=0.04,st=0.01):
    """small shifts of the clock: the first and the last dip inside the data move independently by up to +-w days"""
    ks=np.concatenate([events(P,T0,l.tc[0],l.tc[-1])[0] for l in L]); a,b=ks.min(),ks.max(); x=np.arange(-w,w+1e-9,st)
    if b==a: return np.full(len(x),P),T0+x
    X,Y=np.meshgrid(x,x,indexing='ij'); dP=(Y-X)/(b-a); return (P+dP).ravel(),(T0+X-a*dP).ravel()
@nb.njit(fastmath=True,cache=True)
def _scan(Ps,starts,ends,t0s,step,N,D,minD,pstep,nmin,cmin):
    nP=len(Ps); zmax=np.zeros(nP); zmin=np.zeros(nP); ph1=np.zeros(nP); ph2=np.zeros(nP); T0=t0s[0]
    for ip in range(nP):
        P=Ps[ip]; nph=int(P/pstep)
        for j in range(nph):
            T=T0+j*pstep; sn=0.; sd=0.; n=0; nc=0; top=0.; bot=0.
            for c in range(len(starts)):
                a=t0s[c]; m=ends[c]-starts[c]; k=np.ceil((a-T)/P); x=(T+k*P-a)/step; dx=P/step; h=0
                while x<m-0.5:
                    i=starts[c]+int(x+0.5)
                    if D[i]>minD[c]: sn+=N[i]; sd+=D[i]; n+=1; h=1
                    x+=dx
                nc+=h
            if n>=nmin and nc>=cmin and sd>0:
                z=-sn/np.sqrt(sd)
                if z>zmax[ip]: zmax[ip]=z; ph1[ip]=T
                if -z>zmin[ip]: zmin[ip]=-z; ph2[ip]=T
    return zmax,zmin,ph1,ph2
def scan(L,dur,lo,hi,nmin=3,cmin=1,os_=2.0):
    a,b=span(L); T=b-a; r=(dur/os_)/T; n=int(np.log(hi/lo)/r)+1; Ps=lo*np.exp(np.arange(n)*r); pk=packl(L,.4); z1,z2,p1,p2=_scan(Ps,*pk,max(L[0].step,dur/4),nmin,cmin); return Ps,z1,z2,p1,p2
EXF=B+'out/extra.json'
def extra(e): return [tuple(x) for x in json.load(open(EXF)).get(str(e),[])] if os.path.exists(EXF) else []
def lines(e): return list(LIST[LIST.epic==e].itertuples())
def f0(x): return 'nan' if x is None or not np.isfinite(x) else f'{x*1e6:.0f}'
def wm(x,s):
    x=np.array(x,float); s=np.array(s,float); k=np.isfinite(x)&np.isfinite(s); x=x[k]; s=s[k]
    if len(x)==0: return np.nan,np.nan
    w=1/s**2; return float((x*w).sum()/w.sum()),float(1/np.sqrt(w.sum()))
