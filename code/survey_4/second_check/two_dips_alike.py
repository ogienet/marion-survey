"""are the dips of a line alike?  trapezoid with free length, way in, middle and depth for every dip, against one common length, way in and depth"""
from meas import *
def go(i,extra=()):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)+[(x,l.dur,0) for x in extra]; X=list(l.tt)+list(extra); out={}
    Ts=l.dur*np.array([0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.35,1.5,1.7,2.0]); Fs=np.array([0.03,0.12,0.2,0.3,0.4,0.5]); ds=np.arange(-0.3,0.301,0.05)*l.dur
    for k in ('PLD','EVE'):
        NN=[];DD=[];box=[]
        for x in X:
            c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]
            if k not in R[c]: NN=None; break
            q=R[c][k]; o=scanit(q,l.dur,D); w=np.abs(o.t-x)<3*l.dur+.1; t=o.t[w]; Q=o.Q[w]; r=o.r[w]; N=np.zeros((len(Ts),len(Fs),len(ds))); Dn=N.copy()
            for a,T in enumerate(Ts):
                for b,f in enumerate(Fs):
                    S=np.array([tpl(t,x+d,T,f) for d in ds]); qs=S@Q; N[a,b]=-(S@r); Dn[a,b]=(S*S).sum(1)-(qs*qs).sum(1)
            NN.append(N/o.sd**2); DD.append(np.maximum(Dn,1e-9)/o.sd**2)
        if NN is None: continue
        G=[np.where(N>0,N*N/Dq,0) for N,Dq in zip(NN,DD)]; best=[]
        for g,N,Dq,x in zip(G,NN,DD,X):
            j=np.unravel_index(np.argmax(g),g.shape); best.append((g[j],Ts[j[0]]*24,Fs[j[1]],ds[j[2]]*24,N[j]/Dq[j],Dq[j]**-.5))
        # common length, way in, depth; middle free: middle chosen for the common depth by iteration
        bj=None
        for a in range(len(Ts)):
            for b in range(len(Fs)):
                dep=np.mean([v[4] for v in best])
                for _ in range(6):
                    jj=[int(np.argmax(2*dep*N[a,b]-dep*dep*Dq[a,b])) for N,Dq in zip(NN,DD)]; sn=sum(N[a,b][m] for N,m in zip(NN,jj)); sd=sum(Dq[a,b][m] for Dq,m in zip(DD,jj)); dep=sn/sd
                g=sn*sn/sd
                if bj is None or g>bj[0]: bj=(g,Ts[a]*24,Fs[b],dep,sd**-.5,[ds[m]*24 for m in jj])
        chi=sum(v[0] for v in best)-bj[0]; nf=3*(len(X)-1); from scipy.stats import chi2 as c2
        # same length and way in as the common fit, own depth
        a=int(np.argmin(abs(Ts*24-bj[1]))); b=int(np.argmin(abs(Fs-bj[2]))); dd=[]
        for N,Dq in zip(NN,DD): m=int(np.argmax(np.where(N[a,b]>0,N[a,b]**2/Dq[a,b],0))); dd.append((N[a,b][m]/Dq[a,b][m],Dq[a,b][m]**-.5,ds[m]*24))
        d=np.array([v[0] for v in dd]); e=np.array([v[1] for v in dd]); w=1/e**2; m=(d*w).sum()/w.sum(); chd=(((d-m)/e)**2).sum()
        print(f"{i} {l.e} {k}: one shape for all: T {bj[1]:.1f} h, way in {bj[2]:.2f}, depth {f0(bj[3])}+-{f0(bj[4])} chi2 gain {bj[0]:.0f}; free shapes gain {chi:.1f} more for {nf} numbers (p {c2.sf(chi,nf):.3f}); depths with the common shape "+' '.join(f"{x+v[2]/24:.3f}: {f0(v[0])}+-{f0(v[1])} ({v[0]/v[1]:.1f}s)" for x,v in zip(X,dd))+f" differ {np.sqrt(chd) if len(X)==2 else 0:.1f}s chi2 {chd:.1f}/{len(X)-1} | free: "+' '.join(f"[T{v[1]:.1f} in{v[2]:.2f} {f0(v[4])}]" for v in best),flush=True)
        out[k]=dict(bj=bj,dd=dd,chi=chi,nf=nf,chd=chd,best=best)
    pickle.dump(out,open(f'{B}out/alike_{i}.pkl','wb'))
if __name__=='__main__':
    for a in sys.argv[1:]:
        v=a.split(':')
        try: go(int(v[0]),[float(x) for x in v[1].split(',')] if len(v)>1 else ())
        except Exception:
            import traceback; traceback.print_exc()
