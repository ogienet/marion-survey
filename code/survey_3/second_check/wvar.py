"""weak lines: is the result of the best-weight curve stable against the trend and roll model?  Same pixel weights, other trend steps and roll windows; also the average over all of them.
Second: weights trained on alternate 4-day blocks only and applied to the other blocks (no dip is weighted with weights learnt near it)."""
import run_sig as rs
from run_sig import *
import place2, io, contextlib, pickle
from place2 import evfun, cinv, EX
def test(Q,P,T0,dur,oth):
    L=lcset(Q,dur,oth) if oth else lcset(Q,dur); N=nullscan(L,P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; er=float(np.std(d0)); k=N['zr']>-50
    return N['claimr'][0],er,float(np.nanmax(N['dr'][k])),N['claimr'][2],int(N['claim'][2])
for no in [int(x) for x in sys.argv[1:]]:
    e=int(LIST[LIST.no==no].epic.iloc[0]); T=time.time()
    try:
        with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,nos=[no],keep=False,nn=40)
        rows=list(LIST[LIST.epic==e].itertuples()); r=[x for x in rows if x.no==no][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows if x.no!=no]+EX.get(e,[]); out,W,L0=ret[no]; s=f"#{no} {e}:"; Z=[]
        for dt,win,deg in ((0.5,5.,4),(0.75,5.,4),(1.0,5.,4),(1.5,5.,4),(0.75,3.,5),(1.0,3.,5),(0.75,8.,5),(1.0,8.,5)):
            Q=[]
            for q in W:
                k=Camp(); k.__dict__.update(q.__dict__); k.A=design(q.t,dt,q.s,q.b,win,deg,CH[str(e)][str(q.c)]['prots']); k.good,k.sg,k.res=robust_fit(k.y,k.A,dn=DN.get(e,4.5)); Q.append(k)
            a=test(Q,P,T0,dur,oth); Z.append(a[0]/a[1]); s+=f" [{dt}d w{win:.0f}: {f0(a[0])}+-{f0(a[1])} {a[0]/a[1]:.1f}s other {f0(a[2])}]"
        s+=f" | median {np.median(Z):.1f}s"
        # block-trained weights
        Q=[]
        for q,l,lm,p in zip(W,L0,lcset([w for w in W],dur,[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]+EX.get(e,[])),out['per']):
            o=q.o; use=p['use']; S=p['S0'].ravel()[use]; evm=evfun(q,lm,dur); tt=np.arange(lm.tc[0]+.15,lm.tc[-1]-.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]+EX.get(e,[]),dur/2+.03)]; N,D=evm(tt); ok=D>0.5*lm.full; ZZ=(-N[ok]/np.sqrt(D[ok])[:,None])[:,use]; blk=np.floor(tt[ok]/4.0).astype(int)%2; fl=np.nan_to_num(o.g[q.g].reshape(q.g.sum(),-1))[:,use]; y=np.zeros(len(q.t)); b=np.floor(q.t/4.0).astype(int)%2
            for v in (0,1):
                tr=ZZ[blk!=v]; Ci=cinv(tr.T@tr/len(tr),p['reg'],1e9); w=Ci@S/(S@Ci@S); yy=fl@w; y[b==v]=(yy-np.median(yy))[b==v]
            # separate offsets for the two block sets: one step function added to the model
            k=Camp(); k.__dict__.update(q.__dict__); step=np.zeros((len(q.t),0)); bl=np.floor(q.t/4.0).astype(int); st=np.array([(bl==v).astype(float) for v in np.unique(bl)[1:]]).T; k.A=np.hstack([q.A,st]); k.y=y; k.good,k.sg,k.res=robust_fit(k.y,k.A,dn=DN.get(e,4.5)); Q.append(k)
        a=test(Q,P,T0,dur,oth); s+=f" | weights from the other blocks: {f0(a[0])}+-{f0(a[1])} {a[0]/a[1]:.1f}s other {f0(a[2])}"
        print(s,'%.0fs'%(time.time()-T),flush=True)
    except Exception as ex:
        import traceback; traceback.print_exc()
