"""line 902: light lost in every column (columns 2-7) during each dip, motion taken from other stars; then the best mixture of 'star A lost light' and 'star B lost light'.
column profile of one star: two Gaussians, fitted to the mean column sums with the Gaia distance and brightness ratio of the two stars."""
from cen4 import *
from scipy.optimize import least_squares
from scipy.special import erf
def prof(j,x,s1,s2,w):
    g=lambda s:.5*(erf((j+.5-x)/s/np.sqrt(2))-erf((j-.5-x)/s/np.sqrt(2))); return (1-w)*g(s1)+w*g(s2)
def prep5(c,stars,n1=20,n2=5,nq=250,dt=2.0,l1=1e-4,l2=1e-3,jj=None):
    o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); g=o.g0; cad=o.cad[g]; t=o.t[g]; tc=TD[c]; f=10**(-.4*(G.phot_g_mean_mag[1]-G.phot_g_mean_mag[0])); fA=1/(1+f); dx=G.px[1]-G.px[0]
    j=np.arange(2,8); C_=np.nansum(np.where(o.val,o.g,0),1)[:,j][g]; med=np.median(C_,0); tot=med.sum()
    jf=np.arange(1,8); Sf=np.nansum(np.where(o.val,o.img,0),0)[jf]; m=lambda p:p[0]*(fA*prof(jf,p[1],p[2],p[3],p[4])+(1-fA)*prof(jf,p[1]+dx,p[2],p[3],p[4])); r=least_squares(lambda p:(m(p)-Sf)/(Sf.sum()*.002),[Sf.sum(),G.px[0]+.12,.6,1.6,.05],bounds=([0,3,.2,.8,0],[1e8,6,1.2,6,.5])); p=r.x; a=prof(j,p[1],p[2],p[3],p[4]); b=prof(j,p[1]+dx,p[2],p[3],p[4])
    print(f"C{c}: column profile: star A at {p[1]:.3f} (Gaia place {G.px[0]:.3f}), widths {p[2]:.2f} {p[3]:.2f} wing {p[4]:.3f}; model/data per column "+' '.join(f'{x/y:.2f}' for x,y in zip(m(p),Sf))+' ; share of A '+' '.join(f'{x:.3f}' for x in a)+' of B '+' '.join(f'{x:.3f}' for x in b))
    Z,q2,ok_=buildq(c,stars,cad,n1,n2,nq); S=spline_basis(t,dt); y=C_/tot-(med/tot); A,pen=solve(t,y[:,0],S,Z,q2,l1,l2,None); yt=y.sum(1); gd,sg,_=pld.clip(np.where(ok_,yt,0),A,pen,6.0); yx=(y*(j-4.5)).sum(1); gd2,_,_=pld.clip(np.where(ok_,yx,0),A,pen,6.0); gd=gd&gd2; gd|=np.abs(t-tc)<.2; gd&=ok_
    return dict(o=o,t=t,y=y,A=A,pen=pen,gd=gd,a=a,b=b,j=j,tc=tc,tot=tot,fA=fA)
def null(P,H,T=None,step=.0102):
    """losses in all columns for boxes (or trapezoids) of length H at every time"""
    t=P['t'][P['gd']]; Q=pld.bmat(P['A'][P['gd']],P['pen']); Y=P['y'][P['gd']]; R_=Y-Q@(Q.T@Y); tt=np.arange(t[0]+.05,t[-1]-.05,step); N=np.full((len(tt),Y.shape[1]),np.nan); D=np.zeros(len(tt))
    def one(x):
        s=tmpl(t,x,H/24) if T is None else trapz(t,x,T[0]/24,T[1]); qs=Q.T@s; d=s@s-qs@qs; return -(s@R_)/max(d,1e-9),d
    for i,x in enumerate(tt): N[i],D[i]=one(x)
    full=np.median(D[D>0]); v,d=one(P['tc']); return tt,N,D,full,v,d
def decide(P,H=4.2,T=None):
    tt,N,D,full,v,d=null(P,H,T); ok=(D>.5*full)&(np.abs(tt-P['tc'])>.3); Z=N[ok]*np.sqrt(D[ok]/d)[:,None]; m=np.median(Z,0); w=np.sqrt((((Z-m)/(1.4826*np.median(np.abs(Z-m),0)))**2).mean(1)); Z=Z[w<5]; C=np.cov(Z.T); Ci=np.linalg.inv(C+np.eye(len(C))*np.trace(C)/len(C)*1e-6); out={}
    AB=np.c_[P['a'],P['b']]; F=np.linalg.inv(AB.T@Ci@AB); x=F@AB.T@Ci@v; nul=(F@AB.T@Ci@Z.T).T; cv=np.cov(nul.T); lab={}
    for nm,q in (('A',P['a']),('B',P['b'])): amp=(q@Ci@v)/(q@Ci@q); r=v-amp*q; lab[nm]=(amp,1/np.sqrt(q@Ci@q),float(r@Ci@r))
    # calibration: plant a dip of the measured depth on A or B at the other times
    dl=[]
    for q,amp in ((P['a'],lab['A'][0]),(P['b'],lab['B'][0])):
        V=Z+amp*q; c2=[]
        for u in (P['a'],P['b']): am=(V@Ci@u)/(u@Ci@u); r=V-am[:,None]*u; c2.append(np.einsum('ij,jk,ik->i',r,Ci,r))
        dl.append(c2[1]-c2[0])      # chi2(B)-chi2(A): positive speaks for A
    dd=lab['B'][2]-lab['A'][2]; return dict(v=v,sd=np.sqrt(np.diag(C)),x=x,cov=cv,lab=lab,dchi=dd,plA=dl[0],plB=dl[1],n=len(Z))
if __name__=='__main__':
    ALL={}
    for lab,extra in (('all 18',None),('channel 40',1)):
        for (n1,n2,nq,dt,l1,l2) in ((20,5,250,2.0,1e-4,1e-3),(20,5,250,1.0,1e-4,1e-3),(20,4,150,2.0,1e-3,1e-2)):
            tot=0; pa=[];pb=[]; s=''
            for c in (111,112):
                base=[k for k,q in pool(c) if k!=e and k!=234541521 and q.scat<1.2e-3 and str(k)[:3] in ('236','234')]; st=base+NEW if extra is None else [k for k in base if str(k).startswith('236')]+NEW
                import io,contextlib; f=io.StringIO()
                with contextlib.redirect_stdout(f): P=prep5(c,st,n1,n2,nq,dt,l1,l2)
                if lab=='all 18' and dt==2.0 and nq==250: print(f.getvalue().strip())
                R=decide(P,T=(5.25,.6)); ALL[lab,n1,nq,dt,c]=R; tot+=R['dchi']; pa.append(R['plA']); pb.append(R['plB'])
                s+=f"\n    C{c}: lost per column 2-7 (ppm of the whole light) "+' '.join(f'{a*1e6:.0f}+-{b*1e6:.0f}' for a,b in zip(R['v'],R['sd']))+f"; mixture: A lost {R['x'][0]*1e6:.0f}+-{np.sqrt(R['cov'][0,0])*1e6:.0f}, B lost {R['x'][1]*1e6:.0f}+-{np.sqrt(R['cov'][1,1])*1e6:.0f}; only A {R['lab']['A'][0]*1e6:.0f}+-{R['lab']['A'][1]*1e6:.0f} chi2 {R['lab']['A'][2]:.1f}, only B {R['lab']['B'][0]*1e6:.0f} chi2 {R['lab']['B'][2]:.1f} -> chi2(B)-chi2(A) {R['dchi']:+.1f}; planted on A: {np.mean(R['plA']):+.1f}+-{np.std(R['plA']):.1f}, on B: {np.mean(R['plB']):+.1f}+-{np.std(R['plB']):.1f}"
            rng=np.random.default_rng(1); a=rng.choice(pa[0],20000)+rng.choice(pa[1],20000); b=rng.choice(pb[0],20000)+rng.choice(pb[1],20000)
            print(f"{lab} {n1}/{nq} dt{dt} l{l1:g}: both dips together chi2(B)-chi2(A) = {tot:+.1f}; dips planted on A give {a.mean():+.1f}+-{a.std():.1f} (as low or lower in {np.mean(a<=tot):.3f}), on B {b.mean():+.1f}+-{b.std():.1f} (as high or higher in {np.mean(b>=tot):.4f})"+s,flush=True)
    pickle.dump(ALL,open(B+'out/cen5.pkl','wb'))
