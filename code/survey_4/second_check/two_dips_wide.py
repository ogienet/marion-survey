"""one event with a wide mask in the training and stiff trends"""
from curves import *
sys.modules['__main__'].Cv=Cv
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def train(q_t,y,A,pen,k): Ag=A[k]; M=Ag.T@Ag; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); return y-A@np.linalg.solve(M,Ag.T@y[k])
J=[(1005,5,2312.99,(-.36,.36)),(1005,16,3337.85,(-.3,.3)),(1007,16,3268.37,(-.3,.35)),(1007,18,3449.40,(-.25,.45))]
fig,ax=plt.subplots(2,4,figsize=(25,11))
for a,(i,c,x,(m0,m1)) in zip(ax.T,J):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); off=0
    for r,dts in enumerate(((1.5,),(3.0,))):
        off=0
        for k,col in (('PLD','k'),('ROLL','tab:green'),('EVE','tab:blue'),('SFF','tab:red')):
            if k not in R[c]: continue
            q=R[c][k]; n0=spl(q.t,q.dt).shape[1]; S=spl(q.t,dts[0]); A=np.hstack([S,q.A[:,n0:]]); pen=np.r_[np.zeros(S.shape[1]),q.pen[n0:]]; mk=(q.t>x+m0)&(q.t<x+m1); g=np.ones(len(q.t),bool)
            for _ in range(5): f=train(q.t,q.y,A,pen,g&~mk); s=1.4826*np.median(np.abs(f[~mk])); g=(np.abs(f)<4.5*s)|mk
            w=np.abs(q.t-x)<1.6; ax[r,J.index((i,c,x,(m0,m1)))].plot((q.t[w]-x)*24,f[w]*1e6-off,'.-',c=col,ms=4,lw=.4); ax[r,J.index((i,c,x,(m0,m1)))].axhline(-off,c=col,lw=.4)
            b=np.arange(x-.75,x+.76,.0833); v=[np.mean(f[(q.t>=u)&(q.t<u+.0833)&g])*1e6 if ((q.t>=u)&(q.t<u+.0833)&g).any() else np.nan for u in b[:-1]]; print(i,c,k,f'spline {dts[0]} d, point noise {s*1e6:.0f}, 2-h means from -18 h:',' '.join(f'{z:.0f}' for z in v)); off+=900
        A_=ax[r,J.index((i,c,x,(m0,m1)))]; A_.axvspan(-l.dur*12,l.dur*12,color='orange',alpha=.15); A_.set_title(f'{i} C{c} {x} spline {dts[0]} d, wide mask'); A_.set_ylim(-3600,700); [A_.axvline((z-x)*24,c='gray',ls=':',lw=.6) for z in R[c]['PLD'].thr if abs(z-x)<1.6]
plt.tight_layout(); plt.savefig(B+'plots/wide.png',dpi=48)
