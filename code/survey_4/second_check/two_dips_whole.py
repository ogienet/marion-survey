"""whole-campaign light curves of the better lines: EVEREST/SFF/own with a slow spline that is trained without deep points"""
from curves import *
sys.modules['__main__'].Cv=Cv
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def rob(t,y,dt):
    A=spl(t,dt); g=np.ones(len(t),bool)
    for _ in range(12):
        c=np.linalg.lstsq(A[g],y[g],rcond=None)[0]; r=y-A@c; s=1.4826*np.median(np.abs(r[g]-np.median(r[g]))); n=(r<3.5*s)&(r>-2.5*s)
        if (n==g).all(): break
        g=n
    return r,s
ids=[int(a) for a in sys.argv[2:]]; rows=[(i,c) for i in ids for c in line(i).camps]
fig,ax=plt.subplots(len(rows),1,figsize=(24,3.1*len(rows)),squeeze=False)
for a,(i,c) in zip(ax[:,0],rows):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); lim=[]
    for n,(k,col) in enumerate((('PLD','k'),('EVE','tab:blue'))):
        q=R[c][k]
        if k=='PLD': kk=q.good&~q.mask; A=q.A[kk]; M=A.T@A; M[np.diag_indices_from(M)]+=q.pen+1e-9*np.trace(M)/len(M); co=np.linalg.solve(M,A.T@q.y[kk]); nS=spl(q.t,q.dt).shape[1]; y=q.y-q.A[:,nS:]@co[nS:]
        else: y=q.y
        r,s=rob(q.t,y,max(1.0,2.5*l.dur)); lim.append(s); off=n*14*lim[0]*1e6; a.plot(q.t,np.clip(r*1e6,-9*lim[0]*1e6 if n==0 else -9*lim[0]*1e6,6*lim[0]*1e6)-off,'.',c=col,ms=2.6); w=np.ones(5)/5; a.plot(q.t,np.clip(np.convolve(r,w,'same')*1e6,-9*lim[0]*1e6,1e9)-off,'-',c='tab:red',lw=.6)
        dd=np.where(r*1e6<-9*lim[0]*1e6)[0]
        if k=='EVE' and len(dd): print(i,c,'points deeper than the picture:',' '.join(f'{q.t[j]:.2f}({r[j]*1e6:.0f})' for j in dd[:40]))
    for x in l.tt: a.axvline(x,c='orange',lw=5,alpha=.3)
    a.set_xlim(q.t[0]-.3,q.t[-1]+.3); a.set_ylim(-24*lim[0]*1e6,7*lim[0]*1e6); a.set_title(f'{i} {l.e} C{c} own (black), EVEREST (blue)',fontsize=9); a.xaxis.set_major_locator(plt.MultipleLocator(5)); a.xaxis.set_minor_locator(plt.MultipleLocator(1))
plt.tight_layout(); plt.savefig(f'{B}plots/{sys.argv[1]}.png',dpi=50); plt.close()
