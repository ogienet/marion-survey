"""fair version of the false alarm test: the strongest noise clock of every scrambled search is refined over the same small shifts (+-0.04 d of first and last dip) that the listed clock gets, and the listed clock is measured at its own start time"""
from vl import *
from fap import roll
from avg import mean_ses
from recount import zlisted
if __name__=='__main__':
    names=sys.argv[1].split(','); nre=int(sys.argv[2]); T00=time.time(); OUT=pickle.load(open(B+'out/fap2.pkl','rb')) if os.path.exists(B+'out/fap2.pkl') else {}
    for no in [int(x) for x in sys.argv[3:]]:
        r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; skip=sigs+extra(e); cutall=list(R['cut'])+[(P,T0,dur)]; single=len(S.cs)==1; rg=(25.,140.,3,2) if P>25 else (max(1.,3*dur),25.,4,1); s=f"#{no} {e} P {P:.3f}"
        for nm in names:
            L=mean_ses(S,dur,cutall,sigs,skip) if nm=='MEAN' else [S.ses(nm,c,dur,cutall,sigs,skip,.01) for c in S.cs]
            if any(l is None for l in L): continue
            z=zlisted(S,R,nm,sigs,dur); rng=np.random.default_rng(1000+no); mx=[]
            for i in range(nre):
                Lr=roll(L,rng,single); Ps,z1,z2,p1,p2=scan(Lr,dur,rg[0],rg[1],rg[2],rg[3],2.0); pk=packl(Lr,.4)
                for zz,pp,sg in ((z1,p1,1),(z2,p2,-1)):
                    j=int(np.argmax(zz)); pg,tg=grid(Ps[j],pp[j],Lr,.04); d,er,k=clocks(pk,pg,tg); mx.append(float(np.nanmax(sg*d/er)))
            mx=np.array(mx); OUT[(no,nm)]=(z,mx); s+=f" | {nm}: listed {z:.1f}; noise {mx.mean():.2f}+-{mx.std():.2f}, highest {mx.max():.1f}; {int((mx>=z).sum())}/{len(mx)} as strong"
        print(s,'%.0fs'%(time.time()-T00),flush=True); pickle.dump(OUT,open(B+'out/fap2.pkl','wb'))
