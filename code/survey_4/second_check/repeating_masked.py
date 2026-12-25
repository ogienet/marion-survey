"""cross-check of the joint fit: correction trained ONLY on points outside the dips (all listed dips masked), then the plain mean of the corrected light inside the dips"""
from vl import *
from lib import tmpl
out=[]
for r in LIST.itertuples():
    no=int(r.no); e=int(r.epic); S=Star(e); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in lines(e)]; s=f"#{no}"
    for nm in ('PLD','ROLL'):
        a=b=0.
        for c in S.cs:
            o=S.prep(nm,c,R['cut'],sigs); q=o.q; g=o.g; k,tk=events(P,T0,q.t[0],q.t[-1]); w=np.zeros(len(q.t))
            for t in tk: w+=tmpl(q.t,t,dur)
            w=np.where(g,w,0); a+=-(w*o.clean).sum()/o.sg**2; b+=(w).sum()/o.sg**2
        s+=f" {nm} masked {a/b*1e6:.0f} joint {R[nm]['d']*1e6:.0f}"
        if nm=='PLD': out.append((R[nm]['sig'],a/b/R[nm]['d']))
    print(s)
x=np.array([b for a,b in out if a>5]); print('lines above 5 sigma: masked/joint %.2f +- %.2f'%(x.mean(),x.std()))
