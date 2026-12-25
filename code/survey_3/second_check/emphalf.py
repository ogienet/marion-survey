"""position test without a PSF model: template at zero offset = the star's own mean image during the dips; other places = that image shifted (cubic) by whole-sky offsets. Only for stars without bright neighbours in the stamp."""
import sys, pickle, run_sig as rs
from run_sig import *
from where import lossfun
from scipy.ndimage import shift as ndshift
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def go(no,sub=None,nn=500):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset(own,dur,oth) if oth else lcset(own,dur); a=nullscan(L,P,T0,dur); Tb=T0+a['claimr'][2]; dep=a['claimr'][0]; ax_=np.arange(-10,10.01,1.); EE,NN=np.meshgrid(ax_,ax_); g=np.c_[EE.ravel(),NN.ravel()]; i0=int(np.argmin(np.hypot(*g.T))); rng=np.random.default_rng(4); cl=[]
    while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
    Go=np.zeros(len(g)); Gs=np.zeros((nn,len(g)))
    for q,l in zip(own,L):
        o=q.o; w=o.wcs.wcs; Mi=np.linalg.inv(np.array(w.pc)*np.array(w.cdelt)[:,None]*3600); f,shp=lossfun(q,l,dur); k,tk=events(P,Tb,l.tc[0],l.tc[-1]); tk=tk if sub is None else (tk[:len(tk)//2] if sub=='first' else tk[len(tk)//2:] if sub=='second' else tk[::2] if sub=='odd' else tk[1::2]); I=f(tk); NU=[]
        for P1,T1 in cl:
            k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+.03]; t1=t1[rng.permutation(len(t1))[:len(tk)]]; NU.append(f(t1)*np.sqrt(len(t1)/max(len(tk),1)) if len(t1) else np.zeros(len(I)))
        NU=np.array(NU); wt=np.zeros(len(l.t)); 
        for x in tk: wt+=tmpl(l.t,x,dur)
        idx=np.where(q.g)[0][l.good]; m=wt>0; star=np.nansum(o.g[idx[m]]*wt[m][:,None,None],0)/wt[m].sum(); star=np.where(o.val,star,0); cx,cy=ch[str(q.c)]['cen']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]; near=((xx-cx)**2+(yy-cy)**2<3.6**2); bg=np.median(star[o.val&~near]) if (o.val&~near).sum()>5 else 0; tm=np.where(near,star-bg,0)
        use=(o.val&((xx-cx)**2+(yy-cy)**2<4.5**2)).ravel(); U=NU[:,use]; C=U.T@U/len(U); d=np.diag(C).copy(); C=.97*C+.03*np.diag(d)+np.eye(len(C))*.02*np.median(d); Ci=np.linalg.inv(C)*(len(U)-len(C)-2)/len(U)
        M=np.array([np.clip(ndshift(tm,(D[1],D[0]),order=1),0,None).ravel()[use] for D in (Mi@g.T).T]); W=M@Ci; bb=(W*M).sum(1); A=W@I[use]; Go+=np.where(A>0,A*A/bb,0); base=dep*tm.ravel()[use]*1.0; As=(U+base)@W.T; Gs+=np.where(As>0,As*As/bb,0)
    j=int(np.argmax(Go)); off=np.hypot(*g[j]); js=Gs.argmax(1); os_=np.hypot(g[js,0],g[js,1]); dg=Go[j]-Go[i0]; ds=Gs.max(1)-Gs[:,i0]; p1=float((os_>=off-1e-6).mean()); p2=float((ds>=dg-1e-9).mean())
    print(f"#{no} {e} {sub}: with the star's real image: gain at star {Go[i0]:.1f} (z {np.sqrt(Go[i0]):.1f}); best E{g[j,0]:+.0f} N{g[j,1]:+.0f}\" = {off:.1f}\", extra {dg:.1f}; fakes within {np.percentile(os_,68):.1f}\"/{np.percentile(os_,95):.1f}\"; p(offset) {p1:.3f} p(extra) {p2:.3f}",flush=True); 0 and pickle.dump(dict(off=off,E=g[j,0],N=g[j,1],gstar=Go[i0],dg=dg,p1=p1,p2=p2,o68=np.percentile(os_,68),o95=np.percentile(os_,95)),open(f"{B}out/emp{no:02d}.pkl",'wb'))
for n in sys.argv[1:]:
    for sub in ('first','second','odd','even'): go(int(n),sub)
