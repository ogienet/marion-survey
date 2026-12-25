# full set of tests for one line of the list
import sys,time,json; from lib import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
KN=0.7
def lossmaps(S,P,t0s,dur,excl,keep=None):
    """light lost per pixel (e-/s) for each clock zero in t0s, baseline fitted outside the windows; same event rules as the light curve"""
    u=np.ones(len(S.t),bool) if excl is None else ~excl
    A=S.A[u]; Y=S.F[u]; t=S.t[u]; G0=A.T@A; H0=A.T@Y; D=dur/24.; e=S.exp; out=[]; dg=np.diag(G0).copy(); w1=D/2*1.15+e/2; L_=max(1.5*D,0.06); need=0.4*L_/e
    for t0 in t0s:
        n=np.round((t-t0)/P); ph=t-t0-n*P; win=np.abs(ph)<w1
        if win.sum()<1: out.append(None); continue
        lo=np.maximum(ph-e/2,-D/2); hi=np.minimum(ph+e/2,D/2); h=np.clip((hi-lo)/e,0,1)
        for k in np.unique(n[win]):
            j=win&(n==k); tc=t0+k*P; i1,i2,i3,i4=np.searchsorted(t,[tc-w1-L_,tc-w1,tc+w1,tc+w1+L_])
            if (h[j]**2).sum()<0.5*max(1.,(D/e)*0.6) or i2-i1<need or i4-i3<need or (keep is not None and int(k) not in keep): h[j]=0
        h=h[win]
        if (h**2).sum()<=0: out.append(None); continue
        Ai=A[win]; G=G0-Ai.T@Ai; G[np.diag_indices_from(G)]+=1e-6*np.maximum(dg,1e-12)+S.ridge
        try: C=cho_solve(cho_factor(G,check_finite=False),H0-Ai.T@Y[win],check_finite=False)
        except Exception: out.append(None); continue
        R=Y[win]-Ai@C; out.append(-(h@R)/(h**2).sum())
    return out
def analyse(no,secs=None,tag='',knots=KN,durf=1.0,plot=True,shift0=0.0,maxf=5,verbose=True):
    T0=time.time(); r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz,dur=float(r.period_d),float(r.t0_btjd)+shift0,float(r.dur_h)*durf
    PK=json.load(open(B+'picks.json')); secs=secs or PK[str(tic)]
    g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); 
    if not g.is_t.any(): raise RuntimeError('target not in Gaia list')
    oth=[(q.period_d,q.t0_btjd,q.dur_h) for q in LIST[(LIST.tic==tic)&(LIST.no!=no)].itertuples()]
    cl=[(P,tz,dur)]+oth; Ss=[]; info=[]
    for s in secs:
        f=B+'cut/%d_s%04d.npz'%(tic,s)
        if not os.path.exists(f): continue
        try:
            S=load(tic,s,g,r)
            if not (0.6<S.scale<1.6) or S.F[:,S.ap].sum(1).mean()<0.4*S.apT: info.append((s,'star not on the chip or scene wrong, scale %.2f'%S.scale)); continue
            S=clean(S,cl)
            if len(S.t)<200: continue
            S=design(S,knots,cl,maxf)
        except Exception as ex: info.append((s,'ERR '+repr(ex)[:60])); continue
        S.oth=np.zeros(len(S.t),bool)
        for (p2,t2,d2) in oth: S.oth|=in_clock(S.t,p2,t2,d2,0.012+S.exp/2)
        S.own=in_clock(S.t,P,tz,dur,0.02+S.exp/2)
        sg={}
        for w in ('f1','f3'): prep(S,w); sg[w]=S.sig
        S.best=min(sg,key=sg.get); S.sg=sg; Ss.append(S)
    out=dict(no=int(no),tic=tic,period_d=P,t0=tz,dur=dur,sectors=[S.s for S in Ss],kinds=[S.kind+str(int(round(S.exp*86400))) for S in Ss],info=info)
    step=float(np.clip(dur/24/5,0.004,0.01)); 
    if P>15: step=0.012
    # A: at the claimed clock (its own windows present), B: everywhere else (its own dips taken out)
    def scan(phs,ex,w=None):
        for S in Ss: prep(S,w or S.best,ex(S))
        o=[]
        for p in phs:
            c=clock(Ss,P,tz+p,dur); o.append((np.nan,np.nan,0) if c is None else (c[0],c[1],len(c[2])))
        return np.array(o,float)
    nA=int(np.ceil(0.03/step)); pA=np.arange(-nA,nA+1)*step; pA=np.clip(pA,-0.03,0.03)
    a=scan(pA,lambda S:S.oth); c0=clock(Ss,P,tz,dur)
    if c0 is None: out['n']=0; return out,None
    E=c0[2]
    gap=0.03+dur/24+0.02; pB=np.arange(gap,P-gap,step)
    b=scan(pB,lambda S:S.oth|S.own); zB=b[:,0]/b[:,1]; good=np.isfinite(zB)&(b[:,2]>=max(1,0.35*len(E)))
    zg=zB[good]; med=np.median(zg); sc=max(1.0,1.4826*np.median(np.abs(zg-med))); sd=np.std(zg)
    zA=a[:,0]/a[:,1]; z0=c0[0]/c0[1]
    k=int(np.nanargmax(zA)); 
    # blocks of 0.06 d: the same freedom of +-0.03 d for the shifted clocks
    blk=np.floor((pB-pB[0])/0.06).astype(int); mx=[]; dmx=[]
    for q in np.unique(blk):
        j=(blk==q)&good
        if j.sum()>=max(1,0.5*0.06/step): i=np.where(j)[0][np.argmax(zB[j])]; mx.append(zB[i]); dmx.append(b[i,0])
    mx=np.array(mx); dmx=np.array(dmx)
    err=c0[1]*sc
    out.update(n=len(E),depth=c0[0]*1e6,err=err*1e6,white=c0[1]*1e6,redf=sc,sdf=float(sd),sigma=(c0[0]/c0[1])/sc,
      best_dt=float(pA[k]),best_depth=a[k,0]*1e6,best_sigma=float(zA[k]/sc),n_other=len(mx),deepest_other=float(dmx[np.argmax(mx)]*1e6) if len(mx) else np.nan,deepest_other_sigma=float(mx.max()/sc) if len(mx) else np.nan,
      n_other_ge4=int((mx/sc>=4).sum()),rank=int((mx>=zA[k]).sum()),n_fine=int(good.sum()))
    # events at the best zero within +-0.03 d
    tb=tz+pA[k]
    for S in Ss: prep(S,S.best,S.oth)
    cb=clock(Ss,P,tb,dur); E=cb[2]; w=1/E[:,3]**2
    def wm(m): return ((w[m]*E[m,2]).sum()/w[m].sum()*1e6,sc/np.sqrt(w[m].sum())*1e6) if m.any() else (np.nan,np.nan)
    od=(np.round(E[:,0]).astype(int)%2)==1; o1,e1=wm(od); o2,e2=wm(~od); out.update(odd=o1,odd_e=e1,even=o2,even_e=e2,odd_even_sigma=(o1-o2)/np.hypot(e1,e2) if np.isfinite(o1+o2) else np.nan)
    ps=[]; 
    for s in sorted(set(E[:,4])): m=E[:,4]==s; ps.append((int(s),int(m.sum()))+tuple(round(v) for v in wm(m)))
    out['per_sector']=ps
    # leave out the strongest sector / event
    zt=E[:,2]/E[:,3]; lo=[]
    for s in set(E[:,4]): 
        m=E[:,4]!=s
        if m.any(): v=wm(m); lo.append((v[0]/v[1],int(s)))
    out['loo_sector']=min(lo) if lo else None
    i=np.argsort(-w*E[:,2]); m=np.ones(len(E),bool); m[i[:1]]=False
    if m.any(): v=wm(m); out['loo_event']=v[0]/v[1]
    dv=wm(np.ones(len(E),bool))[0]; out['chi2_ev']=float((((E[:,2]*1e6-dv)/(E[:,3]*1e6*sc))**2).sum()); out['dof_ev']=len(E)-1
    # half phase, with the same freedom
    hs=scan(pA+P/2+pA[k],lambda S:S.oth|S.own); zh=hs[:,0]/hs[:,1]/sc; j=int(np.nanargmax(zh)) if np.isfinite(zh).any() else 0
    out['half_sigma']=float(zh[j]); out['half_depth']=float(hs[j,0]*1e6)
    # aperture / PSF / small aperture depths
    dep={}
    for wv in ('f1','f2','f3'):
        for S in Ss: prep(S,wv,S.oth)
        c=clock(Ss,P,tb,dur); dep[wv]=(round(c[0]*1e6),round(c[1]*sc*1e6))
    out['depth_ap'],out['depth_smallap'],out['depth_psf']=dep['f1'],dep['f2'],dep['f3']
    # sky at the clock, in units of the star light in the aperture
    for S in Ss: S.sky=S.b*len(S.ap)/S.apT; keep=S.A; S.A=np.delete(S.A,[],1)
    zz=[]
    for S in Ss:
        # the sky column itself must leave the design
        kb=S.kb if hasattr(S,'kb') else None
    for S in Ss:
        A0=S.A; nb=A0.shape[1]-4*(len(S.freqs)+(1 if S.freqs else 0))-1; S.A=np.delete(A0,nb,1); S.K=S.A.shape[1]; prep(S,'sky',S.oth); 
        S._A0=A0
    c=clock(Ss,P,tb,dur); zs_=[clock(Ss,P,tz+p,dur) for p in pB[::max(1,len(pB)//60)]]; zs_=np.array([q[0]/q[1] for q in zs_ if q])
    out['sky_sigma']=float((c[0]/c[1]-np.median(zs_))/max(1,1.4826*np.median(np.abs(zs_-np.median(zs_))))); out['sky_ppm']=c[0]*1e6
    for S in Ss: S.A=S._A0; S.K=S.A.shape[1]; prep(S,S.best,S.oth)
    # ------- where is the light lost -------
    rng=np.random.default_rng(1); nb=48; sh=rng.uniform(gap,P-gap,nb) if P>2*gap+0.1 else np.linspace(gap,P-gap,nb); it=Ss[0].it
    M=[]
    for S in Ss:
        L=lossmaps(S,P,[tb],dur,S.oth,keep=set(int(v) for v in E[E[:,4]==S.s,0]))[0]
        if L is None: continue
        N=[x for x in lossmaps(S,P,tz+sh,dur,S.oth|S.own) if x is not None]
        if len(N)<12: continue
        N=np.array(N); Em=1.4826*np.median(np.abs(N-np.median(N,0)),0); use=S.good&(np.hypot(S.xp-S.px[it],S.yp-S.py[it])<5.0)&(Em>0)
        f=np.median(Em[use]); Em=np.maximum(Em,0.3*f); M.append((S,L,N-np.median(N,0),Em,use)); 
    if M:
        ra0,de0=g.ra.values[it],g.dec.values[it]
        def pix(S,ox,oy):
            ra=ra0+ox/3600/np.cos(np.radians(de0)); de=de0+oy/3600; x,y=S.W.all_world2pix(ra,de,0); xt,yt=S.W.all_world2pix(ra0,de0,0); return S.px[it]+x-xt,S.py[it]+y-yt
        def model(ox,oy):
            R=[]
            for S,L,N,Em,use in M:
                x,y=pix(S,ox,oy); Q=prf_eval(S.P,x,y,S.xp[use],S.yp[use]); w=1/Em[use]**2; Q=Q-(Q@w/w.sum())[:,None]; R.append(Q/Em[use])
            return np.hstack(R)
        def model_i(ix):
            R=[]
            for S,L,N,Em,use in M:
                Q=prf_eval(S.P,S.px[ix],S.py[ix],S.xp[use],S.yp[use]); w=1/Em[use]**2; Q=Q-(Q@w/w.sum())[:,None]; R.append(Q/Em[use])
            return np.hstack(R)
        def vec(sel): return np.concatenate([ (lambda v,Em,w: (v-(v@w/w.sum()))/Em)(sel(m)[m[4]],m[3][m[4]],1/m[3][m[4]]**2) for m in M])
        d=vec(lambda m:m[1]); 
        gx,gy=np.meshgrid(np.arange(-63,63.1,4.5),np.arange(-63,63.1,4.5)); gx,gy=gx.ravel(),gy.ravel(); Q=model(gx,gy); q2=(Q**2).sum(1); a_=Q@d/q2; q=np.where(a_>0,a_**2*q2,0); j=int(np.argmax(q)); mapq=q.copy()
        fx,fy=np.meshgrid(np.arange(-9,9.1,1.5),np.arange(-9,9.1,1.5)); fx,fy=fx.ravel()+gx[j],fy.ravel()+gy[j]; Qf=model(fx,fy); qf2=(Qf**2).sum(1); af=Qf@d/qf2; qf=np.where(af>0,af**2*qf2,0); j=int(np.argmax(qf)); bx,by,ba,bq=fx[j],fy[j],af[j],qf[j]
        # target and neighbours
        gs=g.copy(); gs['ox']=(g.ra-ra0)*np.cos(np.radians(de0))*3600; gs['oy']=(g.dec-de0)*3600; gs['sp']=np.hypot(gs.ox,gs.oy); F=10**(-0.4*(gs['T']-20.44)); n_=gs[gs.sp<80]; Qn=model_i(n_.index.values); qn2=(Qn**2).sum(1); an=Qn@d/qn2; qn=np.where(an>0,an**2*qn2,0)
        so=[]; g1,g2=np.meshgrid(np.arange(-40,40.1,2.5),np.arange(-40,40.1,2.5)); g1,g2=g1.ravel(),g2.ravel()
        for S,L,N,Em,use in M:
            x_,y_=pix(S,g1,g2); QQ=prf_eval(S.P,x_,y_,S.xp[use],S.yp[use]); w_=1/Em[use]**2; QQ=(QQ-(QQ@w_/w_.sum())[:,None])/Em[use]; L_=(L[use]-(L[use]@w_)/w_.sum())/Em[use]; q_=(QQ**2).sum(1); a1=QQ@L_/q_; z_=np.where(a1>0,a1**2*q_,0); jj=int(np.argmax(z_)); so.append((S.s,float(g1[jj]),float(g2[jj]),round(float(np.sqrt(z_[jj])),1)))
        out['sec_off']=so
        # noise: the best model plus real noise pictures of shifted clocks
        nb2=min(len(m[2]) for m in M); X=Q; both=np.vstack([Q,Qf]); bq2=(both**2).sum(1); bxs=np.r_[gx,fx]; bys=np.r_[gy,fy]; offs=[]; dqs=[]; amps=[]
        for t_i in range(nb2):
            nv=vec(lambda m:m[2][t_i]); dd=ba*Qf[j]+nv; aa=both@dd/bq2; qq=np.where(aa>0,aa**2*bq2,0); i=int(np.argmax(qq)); offs.append((bxs[i]-bx,bys[i]-by)); dqs.append(qq[i]-qq[len(gx)+j]); amps.append(aa[len(gx)+j])
        offs=np.array(offs); eoff=float(np.sqrt((offs**2).sum(1).mean()/2)); dq95=float(np.percentile(dqs,95)); dqm=float(max(dqs))
        nb_=[]
        for (ii,s_),a1,q1 in zip(n_.iterrows(),an,qn):
            nb_.append(dict(sep=round(s_.sp,1),ox=round(s_.ox,1),oy=round(s_.oy,1),T=round(s_['T'],2),need=round(float(a1/F[ii]),4),dq=round(float(bq-q1),1),is_t=bool(s_.is_t)))
        tt=[x for x in nb_ if x['is_t']][0]; allowed=[x for x in nb_ if not x['is_t'] and x['need']<=1.0 and x['need']>0 and x['dq']<=max(9.2,1.5*dq95)]
        out.update(off_x=float(bx),off_y=float(by),offset=float(np.hypot(bx,by)),offset_err=max(eoff,1.0),loc_snr=float(np.sqrt(bq)),target_dq=tt['dq'],dq95=dq95,dqmax=dqm,target_need=tt['need'],loss_sig_target=float(tt['need']/np.std(amps)*F[it]) if np.std(amps)>0 else np.nan,allowed=allowed,bright_nb=sorted([x for x in nb_ if not x['is_t'] and x['need']<=1.0 and x['need']>0],key=lambda x:x['dq'])[:10],tshift=[(S.s,round(S.tdx,2),round(S.tdy,2)) for S in Ss])
    out['fracT']=[round(float(S.fracT),2) for S in Ss]; out['freqs']=[[(round(f_,3),round(a_*1e6)) for f_,a_ in S.freqs] for S in Ss]; out['sec']=round(time.time()-T0,1)
    if plot:
        fig,ax=plt.subplots(2,4,figsize=(17,7.6)); ax=ax.ravel(); D=dur/24
        tt=np.concatenate([S.tu for S in Ss]); 
        rr=[]; raw=[]
        for S in Ss:
            m=~in_clock(S.t,P,tb,dur,0.01+S.exp/2)&~S.oth; y=getattr(S,S.best); c=np.linalg.lstsq(S.A[m],y[m],rcond=None)[0]; S.rs=y-S.A@c; rr.append(np.where(S.oth,np.nan,S.rs))
            A2=bsp(S.t,4.0); c=np.linalg.lstsq(A2,y,rcond=None)[0]; raw.append(y-A2@c)
        t_=np.concatenate([S.t for S in Ss]); rr=np.concatenate(rr); raw=np.concatenate(raw); ph=(t_-tb+P/2)%P-P/2; wg=np.concatenate([np.full(len(S.t),1/S.sg[S.best]**2) for S in Ss])
        def bn(x,y,w,ed):
            i=np.digitize(x,ed)-1; ok=(i>=0)&(i<len(ed)-1)&np.isfinite(y); W=np.bincount(i[ok],w[ok],len(ed)-1); Y=np.bincount(i[ok],(w*y)[ok],len(ed)-1); return .5*(ed[1:]+ed[:-1]),Y/np.where(W>0,W,np.nan),1/np.sqrt(np.where(W>0,W,np.nan))
        ed=np.arange(-6*D,6*D+1e-9,D/4); x,y,e=bn(ph,rr,wg,ed); ax[0].errorbar(x*24,y*1e6,e*1e6*sc,fmt='o',ms=3,lw=.8); ax[0].axvspan(-dur/2,dur/2,color='r',alpha=.12); ax[0].axhline(0,c='k',lw=.5); ax[0].set_title('L%d TIC%d P=%.4f d=%.2fh T=%.1f\ndepth %.0f+-%.0f (%.1fs) n=%d'%(no,tic,P,dur,r.Tmag,out['depth'],out['err'],out['sigma'],out['n']),fontsize=9)
        ed=np.linspace(-P/2,P/2,min(120,max(40,int(P/D)))+1); x,y,e=bn(ph,rr,wg,ed); ax[1].errorbar(x/P,y*1e6,e*1e6,fmt='.',ms=3,lw=.6); x,y,e=bn(ph,raw,wg,ed); ax[1].plot(x/P,y*1e6,'-',c='orange',lw=1); ax[1].set_title('full phase: clean (blue), slow trend only (orange)',fontsize=9)
        ax[2].plot(pB/P,zB/sc,lw=.5,c='grey'); ax[2].plot(pA/P,zA/sc,'r-',lw=1.5); ax[2].axhline(4,ls=':',c='k'); ax[2].set_title('phase scan (sigma): best %.1f at %+.3fd, other max %.1f (N=%d)\nhalf-phase %.1f, sky %.1f'%(out['best_sigma'],out['best_dt'],out['deepest_other_sigma'],out['n_other'],out['half_sigma'],out['sky_sigma']),fontsize=9)
        for m,cx,lb in ((od,'C0','odd'),(~od,'C3','even')): pass
        nn=np.round((t_-tb)/P).astype(int)%2; ed=np.arange(-4*D,4*D+1e-9,D/3)
        for v,cx,lb in ((1,'C0','odd %.0f+-%.0f'%(o1,e1)),(0,'C3','even %.0f+-%.0f'%(o2,e2))):
            x,y,e=bn(ph[nn==v],rr[nn==v],wg[nn==v],ed); ax[3].errorbar(x*24+v*.03,y*1e6,e*1e6*sc,fmt='o-',ms=3,lw=.8,c=cx,label=lb)
        ax[3].legend(fontsize=8); ax[3].set_title('odd/even %.1f sigma'%out['odd_even_sigma'],fontsize=9)
        psn=np.array([(p[0],p[2],p[3]) for p in ps],float); ax[4].errorbar(range(len(psn)),psn[:,1],psn[:,2],fmt='o'); ax[4].set_xticks(range(len(psn))); ax[4].set_xticklabels(['S%d'%v for v in psn[:,0]],fontsize=8); ax[4].axhline(0,c='k',lw=.5); ax[4].axhline(dv,c='r',lw=.7); ax[4].set_title('per sector',fontsize=9)
        ax[5].errorbar(E[:,1],E[:,2]*1e6,E[:,3]*1e6*sc,fmt='.',lw=.5); ax[5].axhline(0,c='k',lw=.5); ax[5].axhline(dv,c='r',lw=.7); ax[5].set_title('per dip',fontsize=9)
        if M:
            n1=int(np.sqrt(len(gx))); ax[6].imshow(mapq.reshape(n1,n1),origin='lower',extent=(-65,65,-65,65),cmap='viridis'); s_=n_[~n_.is_t]; ax[6].scatter(s_.ox,s_.oy,s=np.clip(400*10**(-0.2*(s_['T']-r.Tmag)),4,900),facecolors='none',edgecolors='w',lw=.8); ax[6].plot(0,0,'r+',ms=12); ax[6].errorbar(bx,by,eoff,eoff,fmt='x',c='m'); ax[6].set_xlim(-65,65); ax[6].set_ylim(-65,65); ax[6].set_title('light-loss place: offset %.1f+-%.1f" (snr %.1f) dq %.1f'%(out['offset'],out['offset_err'],out['loc_snr'],out['target_dq']),fontsize=9)
            S,L,N,Em,use=max(M,key=lambda m:np.max(m[1][m[4]]/m[3][m[4]])); ax[7].imshow((L).reshape(S.ny,S.nx),origin='lower',cmap='RdBu_r',vmin=-np.max(np.abs(L[use])),vmax=np.max(np.abs(L[use]))); ax[7].plot(S.px[it],S.py[it],'k+',ms=12); k_=(g['T']<r.Tmag+4)&(~g.is_t); ax[7].scatter(S.px[k_],S.py[k_],s=20,c='lime',edgecolors='k'); ax[7].set_xlim(-.5,S.nx-.5); ax[7].set_ylim(-.5,S.ny-.5); ax[7].set_title('light lost per pixel, S%d'%S.s,fontsize=9)
        plt.tight_layout(); plt.savefig(B+'plots/L%02d%s.png'%(no,tag),dpi=62); plt.close()
    return out,Ss
def show(o):
    if not o.get('n'): print('L%02d TIC%d no dip covered'%(o['no'],o['tic']),o['info']); return
    print('L%02d TIC%d P=%.4f n=%d depth=%.0f+-%.0f sig=%.1f (red %.2f) | best dt=%+.3f %.0f sig=%.1f | other max %.1f (%.0fppm,N=%d) rank=%d | odd %.0f even %.0f (%.1f) | half %.1f | sky %.1f | ap %s small %s psf %s | off %.1f+-%.1f" snr %.1f tdq %.1f(95%%:%.1f max %.1f) | looS %s looE %.1f chi2 %.0f/%d | %.0fs'%(o['no'],o['tic'],o['period_d'],o['n'],o['depth'],o['err'],o['sigma'],o['redf'],o['best_dt'],o['best_depth'],o['best_sigma'],o['deepest_other_sigma'],o['deepest_other'],o['n_other'],o['rank'],o['odd'],o['even'],o['odd_even_sigma'],o['half_sigma'],o['sky_sigma'],o['depth_ap'],o['depth_smallap'],o['depth_psf'],o.get('offset',-1),o.get('offset_err',-1),o.get('loc_snr',-1),o.get('target_dq',-1),o.get('dq95',-1),o.get('dqmax',-1),None if not o['loo_sector'] else (round(o['loo_sector'][0],1),o['loo_sector'][1]),o.get('loo_event',np.nan),o['chi2_ev'],o['dof_ev'],o['sec']))
    print('    per sector',o['per_sector'],'fracT',o['fracT'],'freq',[f[:2] for f in o['freqs']][:3]); print('    allowed neighbours',o.get('allowed'))
def save(o,tag=''):
    class NE(json.JSONEncoder):
        def default(self,x):
            if isinstance(x,(np.integer,)): return int(x)
            if isinstance(x,(np.floating,)): return float(x)
            if isinstance(x,np.ndarray): return x.tolist()
            return str(x)
    json.dump(o,open(B+'logs/L%02d%s.json'%(o['no'],tag),'w'),cls=NE)
if __name__=='__main__':
    TAG=sys.argv[2] if len(sys.argv)>2 else ''
    for a in sys.argv[1].split(','):
        try:
            o,_=analyse(int(a),tag=TAG); save(o,TAG); show(o); os.system(sys.executable+' '+B+'code/compile.py >/dev/null 2>&1')
        except Exception as ex:
            import traceback; print('L',a,'ERROR',repr(ex)); traceback.print_exc()
        sys.stdout.flush()
