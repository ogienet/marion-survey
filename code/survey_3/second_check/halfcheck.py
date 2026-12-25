"""is the claimed period twice the true one?  dips at claimed times and half way between, in own aperture, pixel-weighted and K2SFF curves; unlisted clocks cut out"""
import sys, run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def weighted(own,e,ch,sigs,dur):
    M=lcset(own,dur,sigs); rng=np.random.default_rng(21); Q=[]
    for q,l in zip(own,M):
        sc=scene(q.o,gaia_px(q.o,e,EPOCH[q.c]),*ch[str(q.c)]['cen']); f,shp=lossfun(q,l,dur); NU=np.array([f(np.sort(rng.uniform(l.tc[0]+.2,l.tc[-1]-.2,6))) for n in range(300)]); ps=sc['psf']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]; use=(q.o.val&((xx-sc['x0'])**2+(yy-sc['y0'])**2<4.5**2)).ravel(); U=NU[:,use]; C=U.T@U/len(U); d=np.diag(C).copy(); C=0.97*C+0.03*np.diag(d)+np.eye(len(C))*0.02*np.median(d); Ci=np.linalg.inv(C); m=ps(sc['x0'],sc['y0']).ravel()[use]; w=Ci@m/(m@Ci@m); y=np.nan_to_num(q.o.g[q.g].reshape(q.g.sum(),-1)[:,use])@w; k=Camp(); k.__dict__.update(q.__dict__); k.y=(y-np.median(y))/sc['co'][0]; k.med=sc['co'][0]; k.good,k.sg,k.res=robust_fit(k.y,k.A); Q.append(k)
    return Q
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; W=weighted(own,e,ch,[(P/2,T0,dur)]+oth,dur)
    for lab,qs in (('own',own),('weighted',W),('sff',S)):
        L=lcset(qs,dur,oth); a=stats(L,P,T0,dur,300); h=clock_fast(L,P,T0+P/2); hr=clock_fast(L,P,T0+P/2+np.arange(-.03,.031,.005)); N=a['N']; ph=N['ph']/P; m=np.abs(ph-0.5)>0.02; b=stats(L,P/2,T0,dur,300)
        print(f"#{no} {lab}: at claimed times {f0(a['depth0'])}+-{f0(a['err'])}; HALF WAY between {f0(h[0][0])} ({h[0][0]/a['err']:.1f}s), refined {f0(np.nanmax(hr[0]))}; share of other clocks at least that deep {(N['dr'][m]>=np.nanmax(hr[0])).mean():.4f}; folded at P/2: {f0(b['depth'])}+-{f0(b['err'])} ({b['sig']:.1f}s, deepest other {f0(b['deepest_other'])})")
        for nm,T in (('claimed',T0),('between',T0+P/2)): print('     ',nm,' '.join(f"{x[2]:.2f}:{x[3]*1e6:.0f}+-{x[4]*1e6:.0f}" for x in dips(L,P,T,a['rand_std'])))
