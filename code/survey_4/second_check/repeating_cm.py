"""does the light of OTHER stars dip at the same moment?  single-event strength at the time of each listed dip on every other star of my list in the same campaign"""
from vl import *
E=[int(x) for x in LIST.epic.unique()]; DH=[1.5,2.3,3.3,5.0,10.0]; Z={}
for e in E:
    S=Star(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]
    for c in S.cs:
        for nm in ('PLD','K2SFF'):
            for h in DH: l=S.ses(nm,c,h/24,[],sigs,sigs,.02); Z[(c,e,nm,h)]=(l.tc[0],l.step,np.where(l.ok,l.z,np.nan).astype(np.float32))
pickle.dump(Z,open(B+'out/cmz.pkl','wb')); OUT={}
def at(k,t):
    a,s,z=Z[k]; i=int(round((t-a)/s)); w=z[max(0,i-1):i+2]
    return float(w[np.nanargmax(np.abs(w))]) if 0<=i<len(z) and np.isfinite(w).any() else np.nan
for r in LIST.itertuples():
    f=f'{B}out/ev{r.no}.pkl'
    if not os.path.exists(f): continue
    R=pickle.load(open(f,'rb')); h=min(DH,key=lambda x:abs(np.log(x/r.dur_h))); s=[]
    tot=[]
    for (c,k,t,a,b,fr) in R['PLD']['ev']:
        for nm in ('PLD','K2SFF'):
            v=np.array([at((c,e,nm,h),t) for e in E if e!=r.epic and (c,e,nm,h) in Z]); v=v[np.isfinite(v)]
            if not len(v): continue
            # the same measure at other times: how often is the mean of the other stars that far from zero
            tr=np.random.default_rng(1).uniform(t-20,t+20,300); m0=[]
            tot.append((c,t,nm,v.mean(),(v>3).sum(),(v<-3).sum(),len(v),v.mean()*np.sqrt(len(v)),a/b if np.isfinite(a) else np.nan)); OUT.setdefault(int(r.no),[]).append(tot[-1])
    g=[x for x in tot if abs(x[7])>3.5 or x[4]>=2]
    print(f"#{r.no} {r.epic}: {len(tot)//2} dips; mean strength of the other stars at the dips PLD {np.mean([x[3] for x in tot if x[2]=='PLD']):+.2f}, K2SFF {np.mean([x[3] for x in tot if x[2]=='K2SFF']):+.2f}; "+('noticed: '+' '.join(f"[C{x[0]} {x[1]:.2f} {x[2]} mean {x[3]:+.1f} over {x[6]} stars, {x[4]} above +3, {x[5]} below -3]" for x in g) if g else 'nothing shared'),flush=True)
pickle.dump(OUT,open(B+'out/cm.pkl','wb'))
