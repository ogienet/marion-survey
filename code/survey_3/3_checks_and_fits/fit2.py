# transit fits of the best stars: batman, 29.4 min exposures integrated, density prior from the Mann relations, own photometry and EVEREST separately
import sys,os,json,time,numpy as np,pandas as pd,pickle; sys.path.insert(0,'/home/claude/marion/k2t/code'); import fit as F,kopp,batman; W='/home/claude/marion/k2t/'; RE=0.0091577
def data(e,k,src,sig):
    d=pd.read_csv(W+f'out/top/{e}.csv'); n=len(sig); oth=np.zeros(len(d),bool)
    for j,s in enumerate(sig):
        if j!=k: oth|=np.abs(d[f'phase_d_{j+1}'])<0.5*s['dur']+0.012
    f,s=('flux','error') if src=='own' else ('flux_everest','error_everest'); g=~oth&d[f].notna(); return d.time_bjd[g].values-2454833,d[f][g].values-1,1/d[s][g].values**2,d.campaign[g].values
def run(e,k,sig,st,src='own',infl=1.,nw=32,ns=1500,rho_free=False,seed=1):
    t,r,w,c=data(e,k,src,sig); s=sig[k]; P,T0=s['P'],s['T0']; rng=np.random.default_rng(seed); ph=(t-T0+P/2)%P-P/2; win=max(.11,1.3*s['dur']+.06); g=np.abs(ph)<win; t,r,w,ph=t[g],r[g],w[g]/infl**2,ph[g]; sg0=1/np.sqrt(w); keep=r>-max(0.02,3*s['depth']); keep&=r<3.0*sg0; t,r,sg0,ph=t[keep],r[keep],sg0[keep],ph[keep]; cyc=np.round((t-T0)/P); mid=T0+P*np.round(np.median(np.unique(cyc))); Tb=t.max()-t.min(); rho0=st['M']/st['R']**3; er=rho0*np.hypot(st['eM']/st['M'],3*st['eR']/st['R'])*(6 if rho_free else 1); eP=.004*P/max(Tb,P)
    m=batman.TransitParams(); m.ecc=0.;m.w=90.;m.limb_dark='quadratic';m.t0=0.; G_=F.GG*F.RHOSUN*86400**2/(3*np.pi)
    def lnp(x):
        t0,p,lk,b,rho,q1,q2,lj=x; kk=np.exp(lk)
        if not(0<=b<1+kk and 0<q1<1 and 0<q2<1 and .005<kk<.6 and rho>0.05*rho0 and -.7<lj<1.2) or abs(t0-mid)>.05 or abs(p-P)>20*eP: return -np.inf
        aR=(G_*rho*p*p)**(1/3.); 
        if b>=aR: return -np.inf
        u1=2*np.sqrt(q1)*q2;u2=np.sqrt(q1)*(1-2*q2); m.per=p;m.rp=kk;m.a=aR;m.inc=np.degrees(np.arccos(b/aR));m.u=[u1,u2]; h=(t-t0+p/2)%p-p/2; y=batman.TransitModel(m,h,supersample_factor=7,exp_time=0.0204335981,max_err=1.).light_curve(m)-1; z=(r-y)/(sg0*np.exp(lj)); return -.5*np.sum(np.minimum(z*z,20.))-len(r)*lj-.5*((rho-rho0)/er)**2-.5*(lj/.3)**2
    k0=np.sqrt(max(s['depth'],1e-4)); x=np.c_[mid+rng.normal(0,.003,nw),P+rng.normal(0,eP*.3,nw),np.log(k0)+rng.normal(0,.12,nw),rng.uniform(.05,.92,nw),rho0*(1+rng.normal(0,.05,nw)),rng.uniform(.15,.6,nw),rng.uniform(.2,.6,nw),rng.normal(0,.05,nw)]; n=8; L=np.array([lnp(v) for v in x]); C=[];LL=[]; dof=n-1
    for i in range(ns):
        for h in(0,1):
            a=np.arange(nw)[h::2]; o=np.arange(nw)[1-h::2]
            if rng.random()<.8: z=((1+rng.random(len(a)))**2)/2; q=x[rng.choice(o,len(a))]; y=q+z[:,None]*(x[a]-q); lz=dof*np.log(z)
            else: i1=rng.choice(o,len(a));i2=rng.choice(o,len(a)); y=x[a]+(2.38/np.sqrt(2*n)*rng.uniform(.3,1.1))*(x[i1]-x[i2])+rng.normal(0,1e-6,(len(a),n)); lz=0.
            l=np.array([lnp(v) for v in y]); acc=np.log(rng.random(len(a)))<lz+l-L[a]; x[a[acc]]=y[acc]; L[a[acc]]=l[acc]
        if i>=ns*2//5: C.append(x.copy()); LL.append(L.copy())
    C=np.concatenate(C);LL=np.concatenate(LL); kk=np.exp(C[:,2]); aR=(G_*C[:,4]*C[:,1]**2)**(1/3.); b=C[:,3]; ci=b/aR; sn=np.sqrt(np.maximum((1+kk)**2-b**2,0))/(aR*np.sqrt(1-ci**2)); T14=C[:,1]/np.pi*np.arcsin(np.clip(sn,0,1))*24; Rs=rng.normal(st['R'],st['eR'],len(kk)); Rp=kk*Rs/RE; f=lambda v:[float(q) for q in np.percentile(v,[50,16,84])]; f2=lambda v:[float(q) for q in np.percentile(v,[2.5,97.5])]
    null=-.5*np.sum(np.minimum((r/sg0)**2,20.)); m.t0=0.; q_=C[LL.argmax()]
    return dict(epic=e,src=src,T0_bjd=[v+2454833 if i==0 else v+2454833 for i,v in enumerate(f(C[:,0]))],P=f(C[:,1]),k=f(kk),b=f(b),b95=f2(b),T14_h=f(T14),aR=f(aR),Rp=f(Rp),Rp95=f2(Rp),graz=float(np.mean(b>1-kk)),p18=float(np.mean(Rp<1.8)),p16=float(np.mean(Rp<1.6)),p25=float(np.mean(Rp>2.5)),rho=f(C[:,4]),rho0=rho0,jit=f(np.exp(C[:,7])),npt=len(r),best=[float(v) for v in q_]),C[::11]
STAR={211904757:dict(R=.3411,M=.3239,T=3554,eT=75),212609826:dict(R=.2162,M=.1854,T=3218,eT=75),212792259:dict(R=.2423,M=.2127,T=3290,eT=75)}
if __name__=='__main__':
    import top; L=[l.split() for l in open(W+'data/groups.txt') if l.strip()]; S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic')
    for a in sys.argv[1:]:
        e=int(a.split(':')[0]); only=int(a.split(':')[1]) if ':' in a else None; sig=top.signals(e,[float(l[2]) for l in L if int(l[1])==e]); st=dict(STAR.get(e,dict(R=float(S.R[e]),M=float(S.M[e]),T=float(S.Teff[e]),eT=90))); st['eR']=st['R']*.032; st['eM']=st['M']*.03
        for k in range(len(sig)):
            if only is not None and k!=only: continue
            for src in('own','everest'):
                fn=W+f'out/top/{e}_{k+1}_{src}_fit.json'; t0=time.time()
                if os.path.exists(fn): v=json.load(open(fn))
                else: v,C=run(e,k,sig,st,src); json.dump(v,open(fn,'w')); np.save(fn[:-5]+'.npy',C.astype('f4'))
                g=lambda q,d:f"{q[0]:.{d}f} (-{q[0]-q[1]:.{d}f} +{q[2]-q[0]:.{d}f})"; Sx,ax,Lx=kopp.insol(v['P'][0],st['R'],st['M'],st['T']); print(f"{e} {src}: P {g(v['P'],5)} T0 {g(v['T0_bjd'],4)} k {g(v['k'],4)} b {g(v['b'],2)} [95% {v['b95'][0]:.2f}-{v['b95'][1]:.2f}] T14 {g(v['T14_h'],2)} h a/R {v['aR'][0]:.1f} Rp {g(v['Rp'],2)} Re [95% {v['Rp95'][0]:.2f}-{v['Rp95'][1]:.2f}]; grazing {v['graz']*100:.0f}%, P(<1.6) {v['p16']*100:.0f}%, P(<1.8) {v['p18']*100:.0f}%, P(>2.5) {v['p25']*100:.0f}%; a {ax:.4f} AU, S {Sx:.2f} {kopp.zone(Sx,st['T'])}; {time.time()-t0:.0f} s",flush=True)
    print('FITDONE',flush=True)
