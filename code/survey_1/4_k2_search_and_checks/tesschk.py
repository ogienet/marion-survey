# does TESS see the K2 signal? all TESS-SPOC full-frame sectors of a star, folded on periods inside the K2 error; compared with the same test at shifted (wrong) epochs
import sys,numpy as np,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2/code'); import tlc,k2pipe as G
from tpfvet import tmpl
Z=np.load('/home/claude/marion/tl_ids.npz')
def sectors(tic): return sorted(int(k[1:]) for k in Z.files if tic in Z[k])
def load(tic,R,M,secs=None,extra=(87,88,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,105,106,107)):
    secs=list(secs or sectors(tic))+list(extra); km=float(np.clip(3*G.T14(20.,G.rho_R1(R,M)),0.35,0.7)); T=[];F=[];W=[];I=[]
    with cf.ThreadPoolExecutor(6) as ex:
        for s,(t_,o) in zip(secs,ex.map(tlc.one,[(tic,s,km) for s in secs])):
            if o is None: continue
            t0,dt,n,res,w,info,m=o; t=t0+np.arange(n)*dt+2457000-2454833; g=w>0; T.append(t[g]);F.append(res[g]);W.append(w[g]); I.append((s,dt*1440,round(float(info[0])*1e6),round(m['crowd'],2),round(m['tmag'],2)))
    return T,F,W,I
def test(T,F,W,P,eP,T0,eT0,du,depth,nmc=400,seed=1,exp=600/86400.):
    t=np.concatenate(T);f=np.concatenate(F);w=np.concatenate(W); k=(t.mean()-T0)/P; dP=max(3.5*eP,1e-7); Tb=np.ptp(t)+abs(t.mean()-T0); stp=0.2*du*P/Tb; nP=int(2*np.ceil(dP/stp)+1); Pg=P+np.linspace(-dP,dP,max(nP,3)); rng=np.random.default_rng(seed)
    def best(T00):
        b=(-9,0,0,0,0)
        for p in Pg:
            ph=(t-T00+p/2)%p-p/2; g=np.abs(ph)<0.6*du+0.55*exp
            if g.sum()<3: continue
            q=tmpl(ph[g],du,exp); D=(q*q*w[g]).sum(); N=-(q*f[g]*w[g]).sum(); s=N/np.sqrt(D)
            if s>b[0]: b=(s,p,N/D,1/np.sqrt(D),len(np.unique(np.round((t[g]-T00)/p))))
        return b
    b=best(T0); null=np.array([best(T0+x)[0] for x in rng.uniform(0.04,0.96,nmc)*P]); return b,(null>=b[0]).mean(),np.percentile(null,[50,95,99]),len(Pg)
if __name__=='__main__':
    import pandas as pd; s=pd.read_parquet('/home/claude/marion/k2/data/sample_k2.parquet').set_index('epic')
    # epic tic P eP T0 eT0 dur depth
    a=sys.argv[1:]; e,tic=int(a[0]),int(a[1]); P,eP,T0,eT0,du,dep=[float(v) for v in a[2:8]]; T,F,W,I=load(tic,s.R[e],s.M[e]); print(e,'TIC',tic,'sectors (number, minutes, noise ppm, crowding, Tmag):',I)
    if T: b,p,n,np_=test(T,F,W,P,eP,T0,eT0,du,dep); print(f'  best S/N {b[0]:.2f} at P={b[1]:.6f}, depth {b[2]*1e6:.0f}+-{b[3]*1e6:.0f} ppm (K2 {dep*1e6:.0f}), {b[4]} events, {np_} trial periods; chance of this from wrong epochs {p:.3f} (median {n[0]:.1f}, 95% {n[1]:.1f}, 99% {n[2]:.1f}); expected S/N if real {dep/b[3]:.1f}')
