"""EPIC 247094147: two stars 8.5 arcsec (2.1 px) apart. A = red dwarf (G 14.47, 84 pc), B = background star (G 14.18). Who loses the light?"""
import run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
import pickle
e=247094147; c=13; ch=CH[str(e)]['13']; q=own_campaign(e,c,ch); o=q.o; G=gaia_px(o,e,EPOCH[c]); sc=scene(o,G,G.px[0],G.py[0]); ps=sc['psf']; sh=sc['shift']
XA,YA=G.px[0]+sh[0],G.py[0]+sh[1]; XB,YB=G.px[1]+sh[0],G.py[1]+sh[1]; A=ps(XA,YA); Bm=ps(XB,YB); print('shift',sh,'A at %.2f %.2f, B at %.2f %.2f'%(XA,YA,XB,YB),'shape',sc['shape'],'amplitudes (A, B, const)',sc['co'],'free',sc['free'])
val=o.val; M=np.c_[A[val],Bm[val],np.ones(val.sum())]; k,*_=np.linalg.lstsq(M,o.img[val],rcond=None); FA,FB=k[0],k[1]; print('least squares star fluxes A %.0f B %.0f e/s'%(FA,FB)); np.set_printoptions(linewidth=200,suppress=True,precision=0); print('residual image'); R0=o.img-(k[0]*A+k[1]*Bm+k[2]); print(np.round(np.where(val,R0,np.nan)))
yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]
apA=((xx>=3)&(xx<=5)&(yy>=2)&(yy<=5)&val).astype(float); apB=((xx>=0)&(xx<=2)&(yy>=1)&(yy<=5)&val).astype(float)
print('share of A light: in half A %.2f, in half B %.2f ; share of B light: in half A %.2f, in half B %.2f'%((A*apA).sum(),(A*apB).sum(),(Bm*apA).sum(),(Bm*apB).sum()))
from types import SimpleNamespace as NS
rows=[NS(no=99,period_d=5.61362,t0_bkjd=2992.222,dur_h=1.3)]; sigs=[(5.61362,2992.222,1.3/24)]
def lc(ap):
    w=Camp(); w.__dict__.update(q.__dict__); y=np.nansum(o.g[q.g]*ap,axis=(1,2)); w.med=np.median(y); w.y=y/w.med-1; w.good,w.sg,w.res=robust_fit(w.y,w.A); return w
wA,wB=lc(apA),lc(apB); rng=np.random.default_rng(9)
for i,r in enumerate(rows):
    P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]; L=lcset([q],dur); a=stats(L,P,T0,dur,300); Tb=T0+a['off']; s=f"#{r.no} P={P} both stars: {f0(a['depth'])}+-{f0(a['err'])} ({a['sig']:.1f}s, n {a['ndips']}, deepest other {f0(a['deepest_other'])}) = {a['depth']*q.med:.1f}+-{a['err']*q.med:.1f} e/s |"
    for nm,w in (('half A',wA),('half B',wB)):
        l=lcset([w],dur); b=stats(l,P,Tb,dur,0); s+=f" {nm}: {b['depth0']*w.med:.1f}+-{b['err']*w.med:.1f} e/s ({b['sig0']:.1f}s)"
    print(s)
    f,shp=lossfun(q,L[0],dur); k_,tk=events(P,Tb,L[0].tc[0],L[0].tc[-1]); I=f(tk); NU=[]
    while len(NU)<500:
        P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); kk,t1=events(P1,T1,L[0].tc[0],L[0].tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+0.03]
        if len(t1)<max(1,0.5*len(tk)): continue
        NU.append(f(t1)*np.sqrt(len(t1)/len(tk)))
    NU=np.array(NU); use=val.ravel(); C=NU[:,use].T@NU[:,use]/len(NU); d=np.diag(C).copy(); C=0.97*C+0.03*np.diag(d)+np.eye(len(C))*0.02*np.median(d); Ci=np.linalg.inv(C)*(len(NU)-len(C)-2)/len(NU); v=I[use]; a1,b1=A.ravel()[use],Bm.ravel()[use]
    MM=np.c_[a1,b1]; H=MM.T@Ci@MM; Hi=np.linalg.inv(H); x=Hi@(MM.T@Ci@v); er=np.sqrt(np.diag(Hi)); chi0=v@Ci@v; one=lambda m:( (m@Ci@v)**2/(m@Ci@m), (m@Ci@v)/(m@Ci@m)); gA,aA=one(a1); gB,aB=one(b1)
    # empirical check with the null images
    X=(Hi@(MM.T@Ci@NU[:,use].T)).T
    print(f"    two-star fit: A loses {x[0]:.1f}+-{er[0]:.1f} (null scatter {X[:,0].std():.1f}) e/s = {x[0]/FA*1e6:.0f} ppm of A; B loses {x[1]:.1f}+-{er[1]:.1f} ({X[:,1].std():.1f}) e/s = {x[1]/FB*1e6:.0f} ppm of B | chi2 gain: only A {gA:.1f} ({aA/FA*1e6:.0f} ppm of A), only B {gB:.1f} ({aB/FB*1e6:.0f} ppm of B); difference {gA-gB:+.1f}")
    print('    lost light per pixel (e/s):'); print(np.round(I.reshape(shp),1))
    pickle.dump(dict(x=x,er=er,gA=gA,gB=gB,FA=FA,FB=FB,I=I.reshape(shp),img=o.img,val=val,XA=XA,YA=YA,XB=XB,YB=YB),open(f"{B}out/double{r.no:02d}.pkl",'wb'))
