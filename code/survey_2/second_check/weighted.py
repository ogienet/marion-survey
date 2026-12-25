"""second own light curve: every pixel weighted by the star's PSF and the pixel noise covariance; weights come from random OTHER clocks only (claimed dips cut out), then the usual shifted-clock test"""
import run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
import pickle
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def run(e,nn=300):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ex=EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]
    for q in own: q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*((q.G.px[0],q.G.py[0]) if e==247094147 else ch[str(q.c)]['cen']))
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]+ex; M=lcset(own,dur,sigs+ex); rng=np.random.default_rng(21); Q=[]
        for q,l in zip(own,M):
            f,shp=lossfun(q,l,dur); NU=[]
            nev=max(3,int((l.tc[-1]-l.tc[0])/P))
            for n in range(nn): NU.append(f(np.sort(rng.uniform(l.tc[0]+0.2,l.tc[-1]-0.2,nev))))
            NU=np.array(NU); ps=q.sc['psf']; x0,y0=q.sc['x0'],q.sc['y0']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]; use=(q.o.val&((xx-x0)**2+(yy-y0)**2<4.5**2)).ravel(); U=NU[:,use]; C=U.T@U/len(U); d=np.diag(C).copy(); C=0.97*C+0.03*np.diag(d)+np.eye(len(C))*0.02*np.median(d); Ci=np.linalg.inv(C); m=ps(x0,y0).ravel()[use]; w=Ci@m/(m@Ci@m)
            fl=np.nan_to_num(q.o.g[q.g].reshape(q.g.sum(),-1)[:,use]); y=fl@w; k=Camp(); k.__dict__.update(q.__dict__); F0=q.sc['co'][0]; k.y=(y-np.median(y))/F0; k.med=F0; k.good,k.sg,k.res=robust_fit(k.y,k.A); Q.append(k)
        L=lcset(Q,dur,oth) if oth else lcset(Q,dur); s=stats(L,P,T0,dur,600); g=grp(dips(L,P,T0+s['off'],s['rand_std']))
        print(f"#{r.no} {e} P={P} pixel-weighted own: {f0(s['depth'])}+-{f0(s['err'])} ({s['sig']:.1f}s; zcal {s['zcal']:.1f}) n {s['ndips']} deepest other {f0(s['deepest_other'])} rank {s['rankd']}/{s['n_other']} random>= {s['rand_ge']}/600 | camp "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in g['camp'].items())+f" | odd/even {g['oe']:.1f}s chi2 {g['chi2']:.0f}/{g['n']-1} positive {g['npos']}/{g['n']}",flush=True)
        pickle.dump(dict(s={k:s[k] for k in s if k!='N'},g=g),open(f"{B}out/wt{r.no:02d}.pkl",'wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        if e==238932751: continue
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
