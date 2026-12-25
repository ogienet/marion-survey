"""how strong a clock does pure noise of the same star give in a full search?  the single-dip strengths of the star with all known and listed dips cut out are cut in pieces and put together in another order
(several campaigns: every campaign is rolled by a random amount; one campaign: 5-day pieces shuffled); then the same search of all periods and starts; dips and brightenings both count."""
from vl import *
import copy
def roll(L,rng,single):
    out=[]
    for l in L:
        m=copy.copy(l); n=len(l.tc)
        if single: b=int(5/l.step); k=int(np.ceil(n/b)); o=rng.permutation(k); ix=np.concatenate([np.arange(i*b,min(n,(i+1)*b)) for i in o])
        else: ix=(np.arange(n)+rng.integers(0,n))%n
        m.N=l.N[ix]; m.D=l.D[ix]; out.append(m)
    return out
if __name__=='__main__':
    names=sys.argv[1].split(','); nre=int(sys.argv[2]); T00=time.time()
    for no in [int(x) for x in sys.argv[3:]]:
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; cutall=list(R['cut'])+[(P,T0,dur)]; single=len(S.cs)==1
        rg=(25.,140.,3,2) if P>25 else (max(1.,3*dur),25.,4,1); s=f"#{no} {e} P {P:.3f} {dur*24:.1f} h"
        for nm in names:
            L=[S.ses(nm,c,dur,cutall,sigs,sigs+extra(e),.01) for c in S.cs]
            if any(l is None for l in L): continue
            L0=[S.ses(nm,c,dur,R['cut'],sigs,sigs+extra(e),.01) for c in S.cs]; Ps,z1,z2,p1,p2=scan(L0,dur,P*.999,P*1.001,rg[2],rg[3],2.0); zl=float(z1.max())
            rng=np.random.default_rng(no); mx=[]
            for i in range(nre): Ps,z1,z2,p1,p2=scan(roll(L,rng,single),dur,rg[0],rg[1],rg[2],rg[3],2.0); mx+= [float(z1.max()),float(z2.max())]
            mx=np.array(mx); s+=f" | {nm}: listed z {zl:.1f}; strongest noise clock {np.mean(mx):.2f}+-{np.std(mx):.2f}, highest {mx.max():.1f}, {int((mx>=zl).sum())}/{len(mx)} as strong"
            pickle.dump((zl,mx),open(f'{B}out/fap{no}_{nm}.pkl','wb'))
        print(s,'%.0fs'%(time.time()-T00),flush=True)
