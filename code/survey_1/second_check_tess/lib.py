# Independent TESS pixel photometry + dip tests. Written from scratch for this check.
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(k,'1')
import numpy as np, pandas as pd, json, warnings
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from scipy.ndimage import map_coordinates
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
warnings.filterwarnings('ignore')
B='/home/claude/skeptic/tess/'
LIST=pd.concat([pd.read_csv(B+x) for x in ('list.csv','list_extra.csv','list_extra2.csv','list_extra3_used.csv') if os.path.exists(B+x)],ignore_index=True); TP=json.load(open(B+'tpfs.json'))
_prf={}
def prf_at(sector,cam,ccd,row,col):
    st='s0001' if sector<=3 else 's0004'
    f=B+'prf/prf_%s_%d_%d.npz'%(st,cam,ccd)
    if not os.path.exists(f): f=B+'prf/prf_s0001_%d_%d.npz'%(cam,ccd)
    if f not in _prf:
        z=np.load(f); _prf[f]={k:z[k] for k in z.files}
    d=_prf[f]; rs=np.array([1,513,1025,1536,2048]); cs=np.array([45,557,1069,1580,2092])
    r=np.clip(row,1,2048); c=np.clip(col,45,2092)
    i=min(3,np.searchsorted(rs,r,'right')-1); j=min(3,np.searchsorted(cs,c,'right')-1)
    u=(r-rs[i])/(rs[i+1]-rs[i]); v=(c-cs[j])/(cs[j+1]-cs[j]); out=0; w=0
    for a,b,k in ((i,j,(1-u)*(1-v)),(i+1,j,u*(1-v)),(i,j+1,(1-u)*v),(i+1,j+1,u*v)):
        key='r%d_c%d'%(rs[a],cs[b])
        if key in d: out=out+k*d[key]; w+=k
    return out/w
def prf_eval(P,xs,ys,xp,yp):
    # P: 117x117 oversampled by 9, xs,ys star positions (n), xp,yp pixel coords (m) -> n x m
    xs=np.atleast_1d(xs)[:,None]; ys=np.atleast_1d(ys)[:,None]
    cx=58+9*(xp[None]-xs); cy=58+9*(yp[None]-ys)
    return map_coordinates(P,[cy.ravel(),cx.ravel()],order=1,mode='constant',cval=0.).reshape(cx.shape)
def tmag(g):
    c=g.phot_bp_mean_mag-g.phot_rp_mean_mag; G=g.phot_g_mean_mag
    t=G-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473
    return np.where(np.isfinite(c),np.where((c>-1)&(c<6),t,G-0.43),G-0.43)
def gaia_of(tic,ra,dec,Tm):
    """neighbours from Gaia DR3; the list positions are epoch 2000 in fact, so the target is matched after 16 yr of proper motion"""
    g=pd.read_csv(B+'gaia/%d.csv'%tic); g['T']=tmag(g); q=LIST[LIST.tic==tic].iloc[0]; best=None
    for yr in (16.,0.):
        r1=ra+q.pmra/3.6e6*yr/np.cos(np.radians(dec)); d1=dec+q.pmdec/3.6e6*yr
        d=np.hypot((g.ra-r1)*np.cos(np.radians(dec)),g.dec-d1)*3600; ok=(d<1.5)&(np.abs(g['T']-Tm)<1.3)
        if ok.any():
            k=d[ok].idxmin(); 
            if best is None or d[k]<best[1]: best=(k,d[k],yr)
    g['is_t']=False
    if best: g.loc[best[0],'is_t']=True
    g['pmra']=g.pmra.fillna(0); g['pmdec']=g.pmdec.fillna(0)
    c=g.loc[best[0]] if best else pd.Series(dict(ra=ra,dec=dec)); g['sep']=np.hypot((g.ra-c.ra)*np.cos(np.radians(dec)),g.dec-c.dec)*3600
    return g[(g['T']<20.5)].reset_index(drop=True)
QB=1|2|4|8|16|32|128|2048|4096
class Sec: pass
def load(tic,s,g,row):
    z=np.load(B+'cut/%d_s%04d.npz'%(tic,s),allow_pickle=True)
    S=Sec(); S.s=s; S.tic=tic; S.kind=str(z['kind']); S.exp=float(z['exp'])/86400.; S.cam=int(z['cam']); S.ccd=int(z['ccd'])
    t=z['t'].astype(float); f=z['f'].astype(np.float32); q=z['q']
    ok=np.isfinite(t)&((q&QB)==0)&np.isfinite(f[:,f.shape[1]//2,f.shape[2]//2])
    ny,nx=f.shape[1:]; S.ny,S.nx=ny,nx
    F=f.reshape(len(t),-1); good=np.isfinite(F[ok]).mean(0)>0.95
    ok&=np.isfinite(F[:,good]).all(1)&(np.abs(F[:,good]).sum(1)>0)
    t=t[ok]; F=F[ok].astype(np.float64); F[:,~good]=0
    yy,xx=np.mgrid[0:ny,0:nx]; S.xp=xx.ravel().astype(float); S.yp=yy.ravel().astype(float); S.good=good
    W=WCS(fits.Header.fromstring(z['wcs'].item() if hasattr(z['wcs'],'item') else str(z['wcs'])),naxis=2); S.W=W
    yr=2018.56+(np.median(t)-1325)/365.25-2016.0
    ra=g.ra+g.pmra/3.6e6*yr/np.cos(np.radians(g.dec)); de=g.dec+g.pmdec/3.6e6*yr
    x,y=W.all_world2pix(ra.values,de.values,0); S.sx,S.sy=x,y
    r0=float(z['r0']); c0=float(z['c0']); S.P=prf_at(s,S.cam,S.ccd,r0+ny/2,c0+nx/2)
    S.r0,S.c0=r0,c0
    it=int(np.where(g.is_t)[0][0]); S.it=it; S.flux0=10**(-0.4*(g['T'].values-20.44))
    # scene offset from the mean picture
    med=np.median(F[::max(1,len(F)//400)],axis=0); S.dx=S.dy=0.
    r=np.hypot(S.xp-x[it],S.yp-y[it]); use=good&(r<5.5)
    for _ in range(4):
        def scene(ddx,ddy): return S.flux0@prf_eval(S.P,x+S.dx+ddx,y+S.dy+ddy,S.xp,S.yp)
        sc=scene(0,0); gx=(scene(.05,0)-scene(-.05,0))/.1; gy=(scene(0,.05)-scene(0,-.05))/.1
        X=np.c_[sc,gx,gy,np.ones(len(sc)),S.xp-x[it],S.yp-y[it]][use]; w=1/np.sqrt(np.maximum(sc[use],1)+100)
        c,*_=np.linalg.lstsq(X*w[:,None],med[use]*w,rcond=None)
        S.dx+=np.clip(c[1]/max(c[0],.2),-.3,.3); S.dy+=np.clip(c[2]/max(c[0],.2),-.3,.3)
        S.dx=np.clip(S.dx,-1,1); S.dy=np.clip(S.dy,-1,1)
    if not (0.6<c[0]<1.6) and med[use].sum()>0.3*S.flux0[it]:      # field where a catalogue brightness is wrong (galaxy, blend): fit the bright sources one by one
        from scipy.optimize import nnls
        f_old=S.flux0.copy(); br=[k for k in np.argsort(-S.flux0)[:12] if S.flux0[k]>0.08*S.flux0[it]]; rest=np.setdiff1d(np.arange(len(S.flux0)),br); S.dx=S.dy=0.
        for _ in range(6):
            Pj=prf_eval(S.P,x+S.dx,y+S.dy,S.xp,S.yp); w=1/np.sqrt(np.maximum(med[use],1)+100); one=np.ones(use.sum()); xx_,yy_=S.xp[use]-x[it],S.yp[use]-y[it]
            Xn=np.c_[Pj[br][:,use].T,one,-one,xx_,-xx_,yy_,-yy_]; am,_r=nnls(Xn*w[:,None],(med[use]-S.flux0[rest]@Pj[rest][:,use])*w); S.flux0[br]=np.maximum(am[:len(br)],1e-3)
            def scene(ddx,ddy): return S.flux0@prf_eval(S.P,x+S.dx+ddx,y+S.dy+ddy,S.xp,S.yp)
            sc=scene(0,0); gx=(scene(.05,0)-scene(-.05,0))/.1; gy=(scene(0,.05)-scene(0,-.05))/.1; X=np.c_[sc,gx,gy,np.ones(len(sc)),S.xp-x[it],S.yp-y[it]][use]; w=1/np.sqrt(np.maximum(sc[use],1)+100); c,*_=np.linalg.lstsq(X*w[:,None],med[use]*w,rcond=None)
            S.dx=float(np.clip(S.dx+np.clip(c[1]/max(c[0],.2),-.3,.3),-1,1)); S.dy=float(np.clip(S.dy+np.clip(c[2]/max(c[0],.2),-.3,.3),-1,1))
        S.refit=[(round(float(g.sep[k]),1),round(float(g['T'][k]),2),round(float(S.flux0[k]/f_old[k]),2)) for k in br[:6]]; S.tratio=float(S.flux0[it]/f_old[it])
        if not 0.5<S.tratio<2.0: c[0]=0.
    S.scale=float(c[0]); sf=S.scale if 0.6<S.scale<1.6 else 1.0; S.flux0=S.flux0*sf; S.px=x+S.dx; S.py=y+S.dy
    S.tdx=S.tdy=0.
    try:
        from scipy.optimize import least_squares
        grp=(g.sep.values<12); far=~grp; near=good&(np.hypot(S.xp-S.px[it],S.yp-S.py[it])<2.6)
        base=S.flux0[far]@prf_eval(S.P,S.px[far],S.py[far],S.xp[near],S.yp[near]); wt=1/np.sqrt(np.maximum(med[near],1)+100)
        def fun(p): return (p[2]*(S.flux0[grp]@prf_eval(S.P,S.px[grp]+p[0],S.py[grp]+p[1],S.xp[near],S.yp[near]))+base+p[3]-med[near])*wt
        q=least_squares(fun,[0,0,1.,np.percentile(med[near],5)],diff_step=[.02,.02,.01,.01]); 
        if abs(q.x[0])<0.6 and abs(q.x[1])<0.6: S.tdx,S.tdy=float(q.x[0]),float(q.x[1]); S.px=np.where(grp,S.px+S.tdx,S.px); S.py=np.where(grp,S.py+S.tdy,S.py)
    except Exception as ex: pass
    PP=prf_eval(S.P,S.px,S.py,S.xp,S.yp); T=S.flux0[it]*PP[it]; O=S.flux0@PP-T; S.Pt=PP[it]; S.T=T; S.O=O
    # sky: plane through the faint pixels
    lev=T+O; idx=np.where(good)[0]; nb=max(30,int(0.35*len(idx))); fa=idx[np.argsort(lev[idx])[:nb]]
    # drop faint pixels that are oddly bright in the mean picture
    m=med[fa]; mm=np.median(m); sd=1.4826*np.median(np.abs(m-mm))+1e-3; fa=fa[np.abs(m-mm)<5*sd]
    Xb=np.c_[np.ones(len(fa)),S.xp[fa]-x[it],S.yp[fa]-y[it]]; cb=np.linalg.pinv(Xb)@F[:,fa].T    # 3 x N
    S.b=cb[0]; sky=(np.c_[np.ones(len(S.xp)),S.xp-x[it],S.yp-y[it]]@cb).T
    # frames with high sky
    b=S.b; mb=np.median(b); lo=np.percentile(b,20); keep=b<mb+max(6*(mb-lo),0.6*abs(mb),30)
    t=t[keep]; F=F[keep]-sky[keep]; F[:,~good]=0; S.b=b[keep]; S.t=t; S.F=F; S.fa=fa; S.skylev=mb
    # per-frame linear fit: target, scene shift
    sc=S.flux0@PP
    def scene2(ddx,ddy): return S.flux0@prf_eval(S.P,S.px+ddx,S.py+ddy,S.xp,S.yp)
    gx=(scene2(.05,0)-scene2(-.05,0))/.1; gy=(scene2(0,.05)-scene2(0,-.05))/.1
    X=np.c_[S.Pt,gx,gy,np.ones(len(sc))][use]; w=1/(sc[use]+max(mb,20)+40)
    H=np.linalg.solve((X*w[:,None]).T@X,(X*w[:,None]).T); par=H@F[:,use].T
    S.psf=par[0]; S.jx=par[1]; S.jy=par[2]
    # apertures
    nv=sc+max(mb,20)+40; rk=T/np.sqrt(nv); cand=np.where(good&(r<3.2)&(T>0.25*(T+O)))[0]
    if len(cand)<3: cand=np.where(good&(r<2.0))[0]
    od=cand[np.argsort(-rk[cand])]; snr=np.cumsum(T[od])/np.sqrt(np.cumsum(nv[od])); n=int(np.argmax(snr))+1; n=min(max(n,3),14)
    S.ap=od[:n]; S.ap2=od[:max(3,n//2)]
    S.fracT=T[S.ap].sum()/(T[S.ap].sum()+O[S.ap].sum()); S.apT=T[S.ap].sum(); S.fT=S.flux0[it]
    S.f1=F[:,S.ap].sum(1)/S.apT; S.f2=F[:,S.ap2].sum(1)/T[S.ap2].sum(); S.f3=S.psf/S.flux0[it]
    return S
def clean(S,claims):
    """remove flares / isolated bad points; claimed windows are never cut on the low side"""
    t=S.t; y=S.f1; n=max(5,int(round(0.5/np.median(np.diff(t)))))|1
    s=pd.Series(y); med=s.rolling(n,center=True,min_periods=3).median().values; r=y-med
    sg=1.4826*np.median(np.abs(r-np.median(r)))
    prot=np.zeros(len(t),bool)
    for (P,t0,d) in claims:
        ph=(t-t0+P/2)%P-P/2; prot|=np.abs(ph)<d/48.+S.exp
    k3=pd.Series(r).rolling(3,center=True,min_periods=1).median().values
    bad=(r>5*sg)|((r<-6*sg)&~prot&(k3>-3*sg)); fl=(k3>3.5*sg); bad|=fl; bad|=np.roll(fl,1)|np.roll(fl,2)
    # noisy stretches (scattered light): scatter in 0.4 d blocks
    blk=np.floor((t-t[0])/0.4).astype(int); d=np.abs(np.diff(y,prepend=y[0])); ms=np.median(d)
    q=pd.Series(d).groupby(blk).transform('median').values; bad|=(q>2.5*ms)
    k=~bad
    for a in ('t','b','f1','f2','f3','psf','jx','jy'): setattr(S,a,getattr(S,a)[k])
    S.F=S.F[k]; return S
def bsp(t,kn):
    cols=[]; g=np.where(np.diff(t)>0.35)[0]; ed=np.r_[0,g+1,len(t)]
    for a,b in zip(ed[:-1],ed[1:]):
        if b-a<8: 
            c=np.zeros(len(t)); c[a:b]=1; cols.append(c[:,None]); continue
        lo,hi=t[a]-1e-6,t[b-1]+1e-6; n=max(1,int(round((hi-lo)/kn))); k=3
        K=np.r_[[lo]*k,np.linspace(lo,hi,n+1),[hi]*k]; M=np.zeros((len(t),n+k)); M[a:b]=BSpline.design_matrix(t[a:b],K,k).toarray(); cols.append(M)
    return np.hstack(cols)
def zs(v):
    m=np.median(v); s=1.4826*np.median(np.abs(v-m))+1e-12; return np.clip((v-m)/s,-8,8)
def design(S,kn,claims,maxf=5):
    t=S.t; A=[bsp(t,kn),np.c_[zs(S.jx),zs(S.jy),zs(S.b)]]
    m=np.ones(len(t),bool)
    for (P,t0,d) in claims: m&=np.abs((t-t0+P/2)%P-P/2)>d/48.*1.25+S.exp/2+0.004
    S.freqs=[]; A=np.hstack(A); y=S.f1
    tn=(t-t.mean())/(t[-1]-t[0])*2
    for it in range(maxf):
        c,*_=np.linalg.lstsq(A[m],y[m],rcond=None); r=(y-A@c)[m]; sg=1.4826*np.median(np.abs(r)); ok=np.abs(r)<4*sg
        f=np.arange(0.4,12,0.004); tt=t[m][ok]; rr=r[ok]
        # bin to <=12 min
        ls=LombScargle(tt,rr); p=ls.power(f,method='fast'); k=int(np.argmax(p)); fa=ls.false_alarm_probability(p[k],maximum_frequency=12,minimum_frequency=.4,method='baluev')
        if fa>1e-8: break
        ff=np.linspace(f[k]-.004,f[k]+.004,17); f0=ff[np.argmax(ls.power(ff))]
        S.freqs.append((float(f0),float(np.sqrt(2)*np.std(rr)*np.sqrt(p[k]))))
        cc=[]
        for h in ((1,2) if it==0 else (1,)):
            u=2*np.pi*f0*h*t; cc+= [np.sin(u),np.cos(u),tn*np.sin(u),tn*np.cos(u)]
        A=np.c_[A,np.array(cc).T]
    S.A=A; S.K=A.shape[1]; S.rid=1e-7
    S.ATA=A.T@A; S.maskc=m
    return S
def prep(S,which='f1',excl=None):
    """prepare the least squares; excl: boolean array of cadences not to be used at all (other known dips)"""
    y=getattr(S,which) if isinstance(which,str) else which
    u=np.ones(len(S.t),bool) if excl is None else ~excl
    S.lc=y; S.u=u; Au=S.A[u]; S.tu=S.t[u]; S.Au=Au; S.yu=y[u]
    S.G=Au.T@Au; S.h=Au.T@S.yu
    # noise: scatter of the residual with claimed windows left out
    m=S.maskc[u]; c=np.linalg.lstsq(Au[m],S.yu[m],rcond=None)[0]; r=S.yu-Au@c; S.sig=1.4826*np.median(np.abs(r[m]-np.median(r[m]))); S.res=r
    S.ridge=1e-9*np.trace(S.G)/S.K
    return S
def events(S,P,t0,dur,margin=0.15):
    """depth of every event of the clock in this sector, baseline fitted outside the windows only"""
    t=S.tu; D=dur/24.; e=S.exp; n=np.round((t-t0)/P); ph=t-t0-n*P
    win=np.abs(ph)<D/2*(1+margin)+e/2
    if not win.any(): return None
    lo=np.maximum(ph-e/2,-D/2); hi=np.minimum(ph+e/2,D/2); h=np.clip((hi-lo)/e,0,1)
    Ai=S.Au[win]; G=S.G-Ai.T@Ai; hh=S.h-Ai.T@S.yu[win]
    G[np.diag_indices_from(G)]+=S.ridge+1e-6*np.maximum(np.diag(S.G),1e-12)
    try: cf=cho_factor(G,check_finite=False)
    except Exception: return None
    c=cho_solve(cf,hh,check_finite=False); r=S.yu[win]-Ai@c; hw=h[win]; nw=n[win]; out=[]
    for k in np.unique(nw):
        j=nw==k; s2=(hw[j]**2).sum()
        if s2<0.5*max(1.,(D/e)*0.6) : continue      # at least ~half the dip covered
        tc=t0+k*P; w1=D/2*(1+margin)+e/2; L_=max(1.5*D,0.06); need=0.4*L_/e
        i1,i2,i3,i4=np.searchsorted(t,[tc-w1-L_,tc-w1,tc+w1,tc+w1+L_])
        if i2-i1<need or i4-i3<need: continue       # data needed on both sides
        d=-(hw[j]*r[j]).sum()/s2; gq=(hw[j]@Ai[j])/s2; v=1/s2+gq@cho_solve(cf,gq,check_finite=False)
        out.append((k,t0+k*P,d,S.sig*np.sqrt(v),S.s))
    return out
def clock(Ss,P,t0,dur):
    ev=[]
    for S in Ss:
        o=events(S,P,t0,dur)
        if o: ev+=o
    if not ev: return None
    E=np.array(ev)
    for _ in range(2):                              # wildly discrepant single events (artefacts, flares) are dropped, same rule for every clock
        if len(E)<5: break
        z=(E[:,2]-np.median(E[:,2]))/E[:,3]; k=np.abs(z)<5.5+0.5*np.sqrt(np.median(z**2)); 
        if k.all() or k.sum()<4: break
        E=E[k]
    w=1/E[:,3]**2; d=(w*E[:,2]).sum()/w.sum(); return d,1/np.sqrt(w.sum()),E
def tgrid(dur,e=0.,span=0.03):
    st=min(0.01,dur/24./4); n=int(np.ceil(span/st)); return np.linspace(-span,span,2*n+1)
def in_clock(t,P,t0,dur,pad): return np.abs((t-t0+P/2)%P-P/2)<dur/48.+pad
