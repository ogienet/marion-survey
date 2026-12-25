"""saturated stars: the image fit cannot use the core, so (1) light lost in a small circle on every catalogued neighbour against what it would have to lose to make the dip, (2) light lost in each part of the star's own image: bleed columns, left, right, top, bottom"""
import run_sig as rs
from run_sig import *
from place2 import evfun,mean_loss,EX
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; j=[x.no for x in rows].index(no); P,T0,dur=sigs[j]; oth=others(sigs,j,EX.get(e,[]))
    for c in camps(r):
        q=own_campaign(e,c,CH[str(e)][str(c)]); o=q.o; g=q.good&(~in_dips(q.t,oth,.03) if oth else True); l=mk(q.t,q.y,q.A,g,dur,'x'); ev=evfun(q,l,dur); k,tk=events(P,T0,l.tc[0],l.tc[-1]); I,n,D=mean_loss(ev,tk,l.full); NU=[]; rng=np.random.default_rng(3)
        while len(NU)<300:
            P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); _,t1=events(P1,T1,l.tc[0],l.tc[-1]); J,n1,D1=mean_loss(ev,t1[~in_dips(t1,[(P,T0,dur)],dur/2+.03)],l.full)
            if J is not None: NU.append(J*np.sqrt(D1/D))
        NU=np.array(NU).reshape(-1,*o.img.shape); I=I.reshape(o.img.shape); G=gaia_px(o,e,EPOCH[c]); yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; x0,y0=G.px[0],G.py[0]; val=o.val; S=np.where(val,o.img,0); tot=I[val].sum(); et=NU[:,val].sum(1).std(); sc=satcols(o); core=np.isin(xx,sc)&val
        s=f"#{no} C{c}: light lost in the whole frame {tot:.0f}+-{et:.0f} e/s of {S.sum():.0f}; saturated columns {list(map(int,sc))}: "
        for nm,m in (('in them',core),('left of them',val&(xx<(sc.min() if len(sc) else x0))),('right',val&(xx>(sc.max() if len(sc) else x0)))): s+=f" {nm} {I[m].sum():.0f}+-{NU[:,m].sum(1).std():.0f} (expected for the star {tot*S[m].sum()/S.sum():.0f});"
        for i in range(1,len(G)):
            if not(-1<G.px[i]<o.img.shape[1] and -1<G.py[i]<o.img.shape[0]) or G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]>10: continue
            m=val&(np.hypot(xx-G.px[i],yy-G.py[i])<1.6); F=10**(-.4*(G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]))*S.sum(); s+=f" | neighbour {G.sep[i]:.1f}\" ({G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]:+.1f} mag): lost there {I[m].sum():.1f}+-{NU[:,m].sum(1).std():.1f} e/s, would need about {0.6*tot:.0f} (a {tot/F*100:.0f}% dip), the star's own share there {tot*S[m].sum()/S.sum():.1f}"
        print(s,flush=True)
