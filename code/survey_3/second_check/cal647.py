"""line 647: could a dip as short as the 5.0 arcsec neighbour allows (1.93 h at most on a circular orbit) look as long as the measured one?
Fake dips of that length (planted at shifted clocks, real dip taken out first, same strength as the real one) go through the same fit; counted: how often the fit gains as much from longer dips as the real data do. The same for fakes of the listed star's length (3.8 h), the other way round."""
import run_sig as rs, pld, pickle, sys
from run_sig import *
e=212881943; c=17; P,T0=6.8518,3349.16; cut=CUT[647]; ANCH=3376.567; CH_=CH[str(e)]; Q=pickle.load(open(f'{B}out/Q_{e}.pkl','rb')); own=[own_campaign(e,c,CH_[str(c)])]; S=[sff_campaign(e,c,CH_[str(c)])]
TT=(1.0,1.5,1.93,2.4,2.8,3.2,3.6,4.0,4.5,5.2,6.0); FF=(1.,.7,.4,0.); DD=np.arange(-.06,.061,.01); tm=1.93; rng=np.random.default_rng(5)
def tr(t,a,T,f): x=np.abs(t[:,None]+(np.arange(9)-4)/9*EXPO-a); fl=f*T/2; ed=T/2; return np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
def tmpl(l,Tb,T,f):
    X=np.zeros(len(l.t)); k,tk=events(P,Tb,l.tc[0],l.tc[-1])
    for a in tk:
        i0,i1=np.searchsorted(l.t,[a-T/48-EXPO,a+T/48+EXPO])
        if i1>i0: X[i0:i1]+=tr(l.t[i0:i1],a,T/24,f)
    return X
def fit(L,R,Tb):
    out={}
    for T in TT:
        b=(0,0,0,0)
        for f in FF:
            for dt in DD:
                n=d=0.
                for l,r in zip(L,R): X=tmpl(l,Tb+dt,T,f); q=l.Q.T@X; n+=-(X@r)/l.seff**2; d+=(X@X-q@q)/l.seff**2
                if n>0 and n*n/d>b[0]: b=(n*n/d,n/d,f,dt)
        out[T]=b
    return out
gain=lambda o:(max(o[T][0] for T in TT)-max(o[T][0] for T in TT if T<=tm+1e-6), max(o[T][0] for T in TT)-max(o[T][0] for T in TT if T<=2.4+1e-6))
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 150
    for nm,L in (('PLD',pld.pset(Q,2.8/24,cut)),('roll',lcset(own,2.8/24,cut)),('K2SFF',lcset(S,2.8/24,cut))):
        W=nullscan(L,P,T0,2.8/24); infl=max(1.,float(np.nanstd(W['d0']))/W['claim'][1]); R0=[l.r for l in L]; re=fit(L,R0,T0); g=gain(re); Tb_=max(TT,key=lambda T:re[T][0]); z,dep,f,dt=re[Tb_]
        R1=[]
        for l,r in zip(L,R0): X=tmpl(l,T0+dt,Tb_,f); R1.append(r+dep*(X-l.Q@(l.Q.T@X)))      # real dip out
        zs,ds,fs,dts=re[1.93]; res={}
        for lab,Tt,ff,dd in (('short 1.93 h',1.93,.74,ds),('long 3.8 h',3.8,.95,re[4.0][1])):
            G=[]
            for i in range(N):
                sh=rng.uniform(.06,.94)*P; Rf=[]
                for l,r in zip(L,R1): X=tmpl(l,T0+sh,Tt,ff); Rf.append(r-dd*(X-l.Q@(l.Q.T@X)))
                o=fit(L,Rf,T0+sh); G.append(gain(o)+(max(TT,key=lambda T:o[T][0]),max(v[0] for v in o.values())))
            res[lab]=np.array(G)
        a,b=res['short 1.93 h'],res['long 3.8 h']
        print(f"{nm}: real gain of longer dips over <=1.93 h: {g[0]:.1f}, over <=2.4 h: {g[1]:.1f} (raw chi2, noise factor {infl:.2f}), best T {Tb_} h | fakes 1.93 h, {ds*1e6:.0f} ppm (n {N}): median gain {np.median(a[:,0]):.1f}, 95% {np.quantile(a[:,0],.95):.1f}, highest {a[:,0].max():.1f}, share as high {np.mean(a[:,0]>=g[0]):.3f}; over 2.4 h share as high {np.mean(a[:,1]>=g[1]):.3f}; best T median {np.median(a[:,2])} | fakes 3.8 h: median gain {np.median(b[:,0]):.1f}, share as low {np.mean(b[:,0]<=g[0]):.3f}",flush=True)
