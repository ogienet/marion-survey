"""line 410: the target (G 17.59) has a brighter star 5.2 arcsec away (G 15.23) and another at 10.7 arcsec (G 14.56).  Who loses the light?
Loss image at the claimed clock against the model image of each Gaia star; noise covariance from other clocks; simultaneous fit of the stars; fakes."""
import run_sig as rs
from run_sig import *
from pixels import scene
from place2 import evfun,mean_loss,cinv
np.set_printoptions(linewidth=220,suppress=True,precision=1)
e=215819745; r=[x for x in LIST.itertuples() if x.epic==e][0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; c=7; ch=CH[str(e)]['7']; q=own_campaign(e,c,ch); o=q.o
G=gaia_px(o,e,EPOCH[c]); sc=scene(o,G,G.px[0],G.py[0]); ps=sc['psf']; sh=sc['shift']; print('scene shift',sh,'shape',sc['shape'],'free stars',sc['free'],'amplitudes',np.round(sc['co'],0))
print(G[['sep','phot_g_mean_mag','phot_rp_mean_mag','phot_bp_mean_mag','parallax','pmra','pmdec','px','py']].head(9).round(2).to_string()); print(np.where(o.val,o.img,np.nan))
yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; ny,nx=o.img.shape
near=[k for k in range(len(G)) if G.sep[k]<16 and G.phot_g_mean_mag[k]<19]; X=[(G.px[k]+sh[0],G.py[k]+sh[1]) for k in near]; M=np.array([ps(*a) for a in X]); val=o.val
A=np.c_[[m[val] for m in M]+[np.ones(val.sum())]].T; F,*_=np.linalg.lstsq(A,o.img[val],rcond=None); print('star fluxes e/s (free fit):',{f'{G.sep[k]:.1f}"':round(float(f)) for k,f in zip(near,F)})
for lab,dd in (('claimed length',dur),('1 h',1/24)):
    L=lcset([q],dd)[0]; N=nullscan([L],P,T0,dd); Tb=T0+N['claimr'][2]; ev=evfun(q,L,dd); k,tk=events(P,Tb,L.tc[0],L.tc[-1]); I,n,Dt=mean_loss(ev,tk,L.full); rng=np.random.default_rng(3); NU=[]
    while len(NU)<500:
        P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); kk,t1=events(P1,T1,L.tc[0],L.tc[-1]); t1=t1[~in_dips(t1,[(P,Tb,dd)],dd/2+.03)]; J,n1,D1=mean_loss(ev,t1,L.full)
        if J is not None and n1>=0.5*n: NU.append(J*np.sqrt(D1/Dt))
    NU=np.array(NU); rr=np.hypot(xx-X[0][0],yy-X[0][1]); use=(val&(rr<5.5)).ravel(); U=NU[:,use]; C=U.T@U/len(U); Ci=cinv(C,0.03,len(U)); v=I[use]
    def fit(ks,v=v):
        T=np.array([M[j].ravel()[use] for j in ks]); H=T@Ci@T.T; x=np.linalg.solve(H,T@Ci@v); return x,np.sqrt(np.diag(np.linalg.inv(H))),float(v@Ci@v-x@(T@Ci@v))
    chi0=float(v@Ci@v); print(f'{lab}: n {n}; chi2 without any star {chi0:.1f} for {use.sum()} pixels')
    for j,k in enumerate(near[:5]): x,er,chi=fit([j]); print(f'   only star at {G.sep[k]:.1f}" (G {G.phot_g_mean_mag[k]:.1f}): loses {x[0]:.1f}+-{er[0]:.1f} e/s = {x[0]/F[j]*1e6:.0f} ppm of that star, chi2 gain {chi0-chi:.1f}')
    x,er,chi=fit([0,near.index([k for k in near if 4<G.sep[k]<6][0])]); b=near.index([k for k in near if 4<G.sep[k]<6][0]); print(f'   target and 5.2" star together: target {x[0]:.1f}+-{er[0]:.1f} e/s ({x[0]/F[0]*1e6:.0f} ppm of it), neighbour {x[1]:.1f}+-{er[1]:.1f} e/s ({x[1]/F[b]*1e6:.0f} ppm of it), chi2 gain {chi0-chi:.1f}')
    XN=np.array([fit([0,b],u)[0] for u in U]); print('   scatter of the same fit at other clocks',XN.std(0)); print('   lost light per pixel, e/s'); print(np.where(val,I.reshape(ny,nx),np.nan)); print('   its error'); print(np.where(val,NU.std(0).reshape(ny,nx),np.nan))
print('target pixel position %.2f %.2f, 5.2" star %.2f %.2f'%(*X[0],*X[b]))
