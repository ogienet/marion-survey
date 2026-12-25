# where is the light lost? full pixel noise covariance from shifted clocks (half the noise pictures for the covariance, half for the test)
import sys,json,time; from run import *
def prepare(no,secs=None,knots=0.7,maxf=5):
    r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz,dur=float(r.period_d),float(r.t0_btjd),float(r.dur_h); g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag)
    PK=json.load(open(B+'picks.json')); secs=secs or PK[str(tic)]; oth=[(q.period_d,q.t0_btjd,q.dur_h) for q in LIST[(LIST.tic==tic)&(LIST.no!=no)].itertuples()]; cl=[(P,tz,dur)]+oth; Ss=[]
    for s in secs:
        if not os.path.exists(B+'cut/%d_s%04d.npz'%(tic,s)): continue
        S=load(tic,s,g,r)
        if not (0.6<S.scale<1.6): continue
        S=clean(S,cl)
        if len(S.t)<200: continue
        S=design(S,knots,cl,maxf); S.oth=np.zeros(len(S.t),bool)
        for (p2,t2,d2) in oth: S.oth|=in_clock(S.t,p2,t2,d2,0.012+S.exp/2)
        S.own=in_clock(S.t,P,tz,dur,0.02+S.exp/2); sg={}
        for w in ('f1','f3'): prep(S,w); sg[w]=S.sig
        S.best=min(sg,key=sg.get); S.sg=sg; prep(S,S.best,S.oth); Ss.append(S)
    return r,g,P,tz,dur,Ss
def locate(no,secs=None,dt=0.,NB=110,lam=0.35,rad=4.6,verbose=True,skip=()):
    r,g,P,tz,dur,Ss=prepare(no,secs); tb=tz+dt; Ss=[S for S in Ss if S.s not in skip]; E=clock(Ss,P,tb,dur)[2]; it=Ss[0].it; rng=np.random.default_rng(5); gap=0.03+dur/24+0.02
    sh=rng.uniform(gap,P-gap,NB); M=[]
    for S in Ss:
        kp=set(int(v) for v in E[E[:,4]==S.s,0])
        if not kp: continue
        L=lossmaps(S,P,[tb],dur,S.oth,keep=kp)[0]
        if L is None: continue
        N=[x for x in lossmaps(S,P,tz+sh,dur,S.oth|S.own) if x is not None]
        if len(N)<24: continue
        use=S.good&(np.hypot(S.xp-S.px[it],S.yp-S.py[it])<rad); N=np.array(N)[:,use]; N=N-np.median(N,0); k=np.abs(N/ (1.4826*np.median(np.abs(N),0)+1e-9)).max(1); N=N[k<max(6,3*np.median(k))]
        C1=np.cov(N[::2].T); 
        def white(C):
            C=(1-lam)*C+lam*np.diag(np.diag(C)); C[np.diag_indices_from(C)]+=0.02*np.median(np.diag(C)); W=np.linalg.cholesky(np.linalg.inv(C)).T; c=W@np.ones(len(C)); c/=np.sqrt(c@c); return lambda X:(lambda Z:Z-np.outer(Z@c,c))(np.atleast_2d(X)@W.T)
        M.append((S,L[use],N[1::2],white(C1),use))
    ra0,de0=g.ra.values[it],g.dec.values[it]
    def pix(S,ox,oy):
        ra=ra0+ox/3600/np.cos(np.radians(de0)); de=de0+oy/3600; x,y=S.W.all_world2pix(ra,de,0); xt,yt=S.W.all_world2pix(ra0,de0,0); return S.px[it]+x-xt,S.py[it]+y-yt
    model=lambda ox,oy: np.hstack([w(prf_eval(S.P,*pix(S,ox,oy),S.xp[u],S.yp[u])) for S,L,N,w,u in M])
    d=np.hstack([w(L) for S,L,N,w,u in M])[0]
    gx,gy=[a.ravel() for a in np.meshgrid(np.arange(-60,60.1,3.),np.arange(-60,60.1,3.))]; Q=model(gx,gy); q2=(Q**2).sum(1)
    def fit(dd,Q,q2): a=Q@dd/q2; return a,np.where(a>0,a**2*q2,0)
    a,q=fit(d,Q,q2); j=int(np.argmax(q)); fx,fy=[v.ravel() for v in np.meshgrid(np.arange(-6,6.1,1.)+gx[j],np.arange(-6,6.1,1.)+gy[j])]; Qf=model(fx,fy); qf2=(Qf**2).sum(1); af,qf=fit(d,Qf,qf2); j=int(np.argmax(qf)); bx,by,ba,bq=fx[j],fy[j],af[j],qf[j]
    F=10**(-0.4*(g['T'].values-20.44)); ii=np.where(g.sep.values<75)[0]; Qn=np.hstack([w(prf_eval(S.P,S.px[ii],S.py[ii],S.xp[u],S.yp[u])) for S,L,N,w,u in M]); qn2=(Qn**2).sum(1); an,qn=fit(d,Qn,qn2)
    # test: put the loss at the target (real noise pictures added) and see how far the best place wanders
    kt=int(np.where(ii==it)[0][0]); nb=min(len(m[2]) for m in M); off=[]; dq=[]; aa=[]; both=np.vstack([Q,Qf]); b2=np.r_[q2,qf2]; X=np.r_[gx,fx]; Y=np.r_[gy,fy]
    for t in range(nb):
        nv=np.hstack([w(N[t]) for S,L,N,w,u in M])[0]; dd=max(an[kt],1e-9)*Qn[kt]+nv; _,qq=fit(dd,both,b2); a0,q0=fit(dd,Qn[kt:kt+1],qn2[kt:kt+1]); k=int(np.argmax(qq)); off.append((X[k],Y[k])); dq.append(qq[k]-q0[0]); aa.append(a0[0])
    off=np.array(off); dq=np.array(dq); rr=np.hypot(off[:,0],off[:,1]); 
    out=dict(no=no,tic=int(r.tic),off_x=float(bx),off_y=float(by),offset=float(np.hypot(bx,by)),err1d=float(np.sqrt((off**2).sum(1).mean()/2)),p_off=float((rr>=np.hypot(bx,by)-0.5).mean()),snr=float(np.sqrt(bq)),tdq=float(bq-qn[kt]),dq95=float(np.percentile(dq,95)),dqmax=float(dq.max()),p_dq=float((dq>=bq-qn[kt]).mean()),amp_sig=float(an[kt]/np.std(aa)),sectors=[m[0].s for m in M],n_noise=nb)
    lim=max(9.,1.3*out['dq95']); nbs=[]
    for k,i in enumerate(ii):
        if i==it: continue
        need=an[k]/F[i]
        if 0<need<=1.0: nbs.append(dict(sep=round(float(g.sep[i]),1),ox=round(float((g.ra[i]-ra0)*np.cos(np.radians(de0))*3600),1),oy=round(float((g.dec[i]-de0)*3600),1),T=round(float(g['T'][i]),2),need=round(float(need),3),dq=round(float(bq-qn[k]),1)))
    nbs=sorted(nbs,key=lambda x:x['dq']); out['nb']=nbs[:8]; out['allowed']=[x for x in nbs if x['dq']<=max(lim,out['tdq']+4)]
    if verbose:
        print('L%02d TIC%d loss place (%.0f,%.0f) = %.1f" +-%.1f p=%.2f | snr %.1f | target dq %.1f (95%% %.1f max %.1f p=%.2f) | target loss %.1f sigma | sectors %s'%(no,r.tic,bx,by,out['offset'],out['err1d'],out['p_off'],out['snr'],out['tdq'],out['dq95'],out['dqmax'],out['p_dq'],out['amp_sig'],out['sectors'])); print('      nearest rivals',[(x['sep'],x['T'],x['need'],x['dq']) for x in nbs[:4]],'ALLOWED' if out['allowed'] else '',[(x['sep'],x['T'],x['need'],x['dq']) for x in out['allowed'][:5]],flush=True)
    json.dump(out,open(B+'logs/loc%02d.json'%no,'w')); return out
if __name__=='__main__':
    PA=json.load(open(B+'picks_all.json')) if os.path.exists(B+'picks_all.json') else {}
    for a in sys.argv[1].split(','):
        try: 
            no=int(a); tic=str(int(LIST[LIST.no==no].tic.iloc[0])); locate(no,secs=PA.get(tic) if len(sys.argv)>2 else None)
        except Exception as ex:
            import traceback; print('L',a,'ERROR',repr(ex)); traceback.print_exc()
