"""which star loses the light?  The real image of a star (effective PSF) is built from the whole campaign: every pixel value at every pointing = sum of stars (Gaia places, POS_CORR motion) x one smooth surface
 (cubic B-splines every 0.5 px, solved linearly).  Then the loss image at the claimed clock is fitted with the light of the listed star, of each neighbour, or both, using the pixel covariance of single events at other times;
 every statement is calibrated with fake dips planted on the listed star and on the neighbour at other clocks.   usage: prf2.py no[:maxdG[:maxsep]] ..."""
import run_sig as rs
from run_sig import *
from place2 import evfun,mean_loss,cinv,REG,EX
import pickle
KN=np.arange(-5.5,5.51,0.5); NB=len(KN)+2
def bs(x):
    T=np.r_[[KN[0]]*3,KN,[KN[-1]]*3]; x=np.asarray(x,float); ok=(x>=KN[0])&(x<KN[-1]-1e-9); M=np.zeros((len(x),NB)); M[ok]=BSpline.design_matrix(x[ok],T,3).toarray(); return M
def satmask(o):
    """pixels to leave out of the image fits: only on stars whose brightest pixels really pile up at the full well (top 1 and top 5 percent of the values agree within half a percent); one pixel sideways, three along the column"""
    m=np.zeros(o.img.shape,bool); f=np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0); mx=np.where(o.val,f.max(0),0); L=None
    for y,x in zip(*np.where(mx>1.3e5)):
        a,b=np.percentile(f[:,y,x],[95,99])
        if a>0.995*b and b>1.3e5: L=max(L or 0,b)
    if L is None: return m
    for y,x in zip(*np.where(mx>0.97*L)): m[max(0,y-3):y+4,x]=True; m[y,max(0,x-1):x+2]=True
    return m
class EPSF:
    def __init__(s,o,G,cen,rad=5.5,ratio=None,verbose=False):
        g=np.where(o.g0)[0]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; X0,Y0=G.px[0],G.py[0]; d=np.hypot(G.px-cen[0],G.py-cen[1])
        s.k=[i for i in range(len(G)) if d[i]<8]; band=lambda m:m
        rp=G.phot_rp_mean_mag.fillna(G.phot_g_mean_mag-.8).values; gm=G.phot_g_mean_mag.values; kp=0.5*(gm+rp); kp=np.where(np.isfinite(kp),kp,25); s.Fk=10**(-0.4*(kp-kp[0])); 
        if ratio: 
            for i,v in ratio.items(): s.Fk[i]=v
        b=int(max(s.k,key=lambda i:s.Fk[i])); s.b=b
        p1=o.pc1[g]-np.median(o.pc1[g]); p2=o.pc2[g]-np.median(o.pc2[g]); s.p1m,s.p2m=np.median(o.pc1[g]),np.median(o.pc2[g])
        # groups of cadences with similar pointing
        q=pd.DataFrame(dict(a=pd.qcut(o.s[g],36,labels=False,duplicates='drop'),b=pd.qcut(o.b[g],4,labels=False,duplicates='drop'))); idx=q.groupby(['a','b']).indices; use=o.val&(np.hypot(xx-cen[0],yy-cen[1])<rad)&~satmask(o)
        F=[];P=[]; ap=np.hypot(xx-cen[0],yy-cen[1])<3.0; fl=np.nansum(np.where(ap&o.val,o.g[g],0),axis=(1,2)); fl/=np.median(fl)
        for i in idx.values():
            if len(i)<6: continue
            F.append(np.nanmedian(o.g[g][i]/fl[i][:,None,None],0)[use]); P.append((np.median(p1[i]),np.median(p2[i])))
        F=np.array(F);P=np.array(P); s.shift=np.zeros(2); s.x=xx[use];s.y=yy[use]; med=np.median(F,0); best=None
        def design_(sh,sl=(1,1)):
            A=0
            for i in s.k:
                if s.Fk[i]/s.Fk[b]<1e-4: continue
                bx=bs((s.x[None,:]-(G.px[i]+sh[0]+sl[0]*P[:,:1])).ravel()); by=bs((s.y[None,:]-(G.py[i]+sh[1]+sl[1]*P[:,1:])).ravel()); A=A+s.Fk[i]*np.einsum('ni,nj->nij',bx,by).reshape(len(bx),-1)
            return A
        # reference frame: the surface may absorb a constant shift; fix it so that the centre of light of the surface is at 0 -> only the slopes of POS_CORR matter for the shape; the shift matters only through the neighbours
        wgt=1/np.sqrt(np.maximum(np.tile(med,(len(F),1)),0)+0.0005*med.max()*1.0+(0.01*np.maximum(np.tile(med,(len(F),1)),0))**2); wgt=wgt.ravel()
        D=np.eye(NB); D2=np.diff(D,2,axis=0); R=np.kron(D2.T@D2,np.eye(NB))+np.kron(np.eye(NB),D2.T@D2); res=[]
        for sl in ((1,1),(-1,-1),(1,-1),(-1,1),(0,0)):
            A=design_((0,0),sl); Aw=A*wgt[:,None]; M=Aw.T@Aw; lam=1e-4*np.trace(M)/len(M); k=np.linalg.solve(M+lam*R+1e-8*np.trace(M)/len(M)*np.eye(len(M)),Aw.T@(F.ravel()*wgt)); r=(F.ravel()-A@k); res.append((float(np.sum((r*wgt)**2)),sl,k,float(np.sqrt(np.mean(r**2))/med.max())))
        res.sort(key=lambda a:a[0]); s.chi,s.sl,s.kc,s.rms=res[0]; s.res=[(round(a[0]),a[1],round(a[3],4)) for a in res]; s.G=G; s.nx,s.ny=nx,ny; s.use=use; s.Ftot=float(np.median(np.nansum(np.where(ap&o.val,o.g[g],0),axis=(1,2)))); s.scale=1.
        gx=np.arange(-5,5.01,0.25); Z=(bs(gx)@s.kc.reshape(NB,NB)@bs(gx).T); s.sum=float(Z.sum()*0.0625); a,b_=np.meshgrid(gx,gx,indexing='ij'); c=(np.hypot(a,b_)<2.5)&(Z>0); s.c0=(float((Z*a)[c].sum()/Z[c].sum()),float((Z*b_)[c].sum()/Z[c].sum()))
    def image(s,X,Y):
        """image (all pixels) of a star with the listed star's flux =1 at X,Y (Gaia frame), median pointing offsets given by caller"""
        yy,xx=np.mgrid[0:s.ny,0:s.nx]; return ((bs(xx.ravel()-X)@s.kc.reshape(NB,NB))*bs(yy.ravel()-Y)).sum(1).reshape(s.ny,s.nx)
def go(no,maxdG=9.,maxsep=13.,nn=500,rad=4.2,vb=True,ratio=None,part=None,save=True):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; ex=EX.get(e,[]); oth=others(sigs,[x.no for x in rows].index(no),ex)
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset(own,dur,oth) if oth else lcset(own,dur); LM=lcset(own,dur,sigs+ex); pr=[]
    for q,l,lm in zip(own,L,LM):
        o=q.o; G=gaia_px(o,e,EPOCH[q.c]); E=EPSF(o,G,ch[str(q.c)]['cen'],ratio=ratio); k,tk=events(P,T0,l.tc[0],l.tc[-1]); n_=len(tk); tk=tk if part is None else (tk[:n_//2] if part=='first' else tk[n_//2:] if part=='second' else tk[k%2==0] if part=='even' else tk[k%2==1]); wt=np.zeros(len(l.t))
        for a in tk: wt+=tmpl(l.t,a,dur)
        if wt.sum()<=0: continue
        idx=np.where(q.g)[0][l.good]; m=wt>0; p1=o.pc1[idx][m]-E.p1m; p2=o.pc2[idx][m]-E.p2m; w=wt[m]/wt.sum()
        def star(i=None,dE=None,dN=None,o=o,G=G,E=E,p1=p1,p2=p2,w=w):   # values bound per campaign (FIX: late binding mixed the campaigns)
            w_=o.wcs.wcs; Mi=np.linalg.inv(np.array(w_.pc)*np.array(w_.cdelt)[:,None]*3600); X,Y=(G.px[i],G.py[i]) if i is not None else (G.px[0]+Mi[0]@np.array([dE,dN]),G.py[0]+Mi[1]@np.array([dE,dN]))
            # average over the pointings during the dips (binned)
            nb=min(12,len(p1)); od=np.array_split(np.argsort(p1),nb); return sum(w[j].sum()*E.image(X+E.sl[0]*np.average(p1[j],weights=w[j]+1e-12),Y+E.sl[1]*np.average(p2[j],weights=w[j]+1e-12)) for j in od)
        yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; X0,Y0=ch[str(q.c)]['cen']; use=(o.val&(np.hypot(xx-X0,yy-Y0)<(rad if not satmask(o).any() else rad+1.0))&~satmask(o)).ravel(); ev=evfun(q,l,dur); evm=evfun(q,lm,dur); tt=np.arange(lm.tc[0]+.15,lm.tc[-1]-.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,sigs+ex,dur/2+.03)]; N,D=evm(tt); ok=D>0.5*lm.full; Z=(-N[ok]/np.sqrt(D[ok])[:,None])[:,use]; blk=np.floor(tt[ok]/2.).astype(int)%2; s=star(0).ravel()[use]; best=None
        for reg in REG+(0.00003,0.00001):
            a_=np.zeros(len(Z))
            for p in (0,1): tr=Z[blk!=p]; Ci=cinv(tr.T@tr/len(tr),reg,1e9); w2=Ci@s/(s@Ci@s); a_[blk==p]=Z[blk==p]@w2
            sc=1.4826*np.median(np.abs(a_-np.median(a_)))
            if best is None or sc<best[0]: best=(sc,reg)
        I,n,Dt=mean_loss(ev,tk,l.full); Ci=cinv(Z.T@Z/len(Z),best[1],1e9)*Dt; rng=np.random.default_rng(12); pr.append(dict(q=q,l=l,G=G,E=E,star=star,use=use,ev=ev,I=I[use],Ci=Ci,Dt=Dt,n=n,reg=best[1],Iimg=I.reshape(o.img.shape)))
    G=pr[0]['G']; rng=np.random.default_rng(12); cl=[]
    while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
    for p in pr:
        NU=[]
        for P1,T1 in cl:
            k,t1=events(P1,T1,p['l'].tc[0],p['l'].tc[-1]); t1=t1[~in_dips(t1,[(P,T0,dur)],dur/2+.03)]; J,n1,D1=mean_loss(p['ev'],t1,p['l'].full) if len(t1) else (None,0,0); NU.append(J[p['use']]*np.sqrt(D1/p['Dt']) if J is not None and n1>=max(1,.5*p['n']) else np.full(p['use'].sum(),np.nan))
        p['NU']=np.array(NU)
    good=np.all([np.isfinite(p['NU']).all(1) for p in pr],0); 
    def fit(Is,Ts):
        """Ts: list over campaigns of matrices (ncomp x npix); common amplitudes"""
        H=sum(T@p['Ci']@T.T for p,T in zip(pr,Ts)); v=sum(T@p['Ci']@I for p,I,T in zip(pr,Is,Ts)); x=np.linalg.solve(H,v); return x,float(v@x),np.sqrt(np.diag(np.linalg.inv(H)))
    Io=[p['I'] for p in pr]; T0s=[p['star'](0).ravel()[p['use']][None,:] for p in pr]; x0,g0,s0=fit(Io,T0s); aN=np.array([fit([p['NU'][j] for p in pr],T0s)[0][0] for j in np.where(good)[0]]); ea=float(np.std(aN)); infl=max(1.,ea/s0[0])
    out=dict(no=no,depth=float(x0[0]),err=ea,g0=g0,rms=[p['E'].rms for p in pr],nb=[]); print(f"#{no} {e}: real-image fit "+' '.join(f"c{p['q'].c}: surface rms {p['E'].rms*100:.2f}% of peak, slopes {p['E'].sl}, reg {p['reg']}" for p in pr)+f"; on the listed star alone: {f0(x0[0])}+-{f0(ea)} ({x0[0]/ea:.1f}s)",flush=True)
    ra0,de0=G.ra[0],G.dec[0]; jj=np.where(good)[0]
    for i in range(1,len(G)):
        E_=(G.ra[i]-ra0)*np.cos(np.radians(de0))*3600; N_=(G.dec[i]-de0)*3600; sp=np.hypot(E_,N_); dg=G.phot_g_mean_mag[i]-G.phot_g_mean_mag[0]
        if sp>maxsep or (np.isfinite(dg) and dg>maxdG): continue
        fk=pr[0]['E'].Fk[i] if np.isfinite(dg) else 1e-4
        Ts=[fk*p['star'](i).ravel()[p['use']][None,:] for p in pr]
        if (np.abs(Ts[0]).max()/fk)<0.02*np.abs(T0s[0]).max(): out['nb'].append((float(sp),float(dg),'off')); print(f"   {sp:.1f}\" dG{dg:+.1f}: off the pixels used"); continue
        x1,g1,s1=fit(Io,Ts); xb,gb,sb=fit(Io,[np.vstack([a,b]) for a,b in zip(T0s,Ts)]); dc=g0*(x0[0]>0)-g1*(x1[0]>0)
        def pl(j,A,T): return [p['NU'][j]+A*t[0] for p,t in zip(pr,T)]
        def dd(Is): a=fit(Is,T0s); b=fit(Is,Ts); return a[1]*(a[0][0]>0)-b[1]*(b[0][0]>0)
        fs=np.array([dd(pl(j,x0[0],T0s)) for j in jj]); fn=np.array([dd(pl(j,x1[0],Ts)) for j in jj]); fb=np.array([fit(pl(j,x0[0],T0s),[np.vstack([a,b]) for a,b in zip(T0s,Ts)])[0] for j in jj]); eb=fb.std(0)
        out['nb'].append((float(sp),float(dg),float(dc),float((fs<=dc).mean()),float((fn>=dc).mean()),float(x1[0]),[float(a) for a in xb],[float(a) for a in eb],float(np.median(fs)),float(np.median(fn))))
        print(f"   {sp:.1f}\" (E{E_:+.1f} N{N_:+.1f}) dG{dg:+.1f}: listed star better by chi2 {dc:+.1f} (fakes on listed star: median {np.median(fs):+.1f}, share as low {np.mean(fs<=dc):.3f}; fakes on this neighbour: median {np.median(fn):+.1f}, share as high {np.mean(fn>=dc):.3f}); if on it, its dip is {x1[0]*100:.2f}%; both free: listed {f0(xb[0])}+-{f0(eb[0])}, neighbour {xb[1]*100:.3f}+-{eb[1]*100:.3f}%",flush=True)
    # free place on a grid, calibrated by fakes on the listed star
    g=[(a,b) for a in np.arange(-10,10.1,1.) for b in np.arange(-10,10.1,1.)]; W=[]
    for p in pr: T=np.array([p['star'](None,a,b).ravel()[p['use']] for a,b in g]); W.append((T@p['Ci'],T))
    bb=sum((w*T).sum(1) for w,T in W); i0=int(np.argmin([np.hypot(*a) for a in g])); okk=bb>0.05*bb[i0]
    def G_(Is): A=sum(w@I for (w,T),I in zip(W,Is)); return np.where(okk&(A>0),A*A/np.maximum(bb,1e-30),0)
    Go=G_(Io); j=int(np.argmax(Go)); w_=np.exp((Go-Go.max())/2/infl**2); w_/=w_.sum(); ga=np.array(g); mE,mN=(w_[:,None]*ga).sum(0); sE,sN=np.sqrt((w_[:,None]*(ga-[mE,mN])**2).sum(0)); fk=[G_([p['NU'][k]+x0[0]*t[0] for p,t in zip(pr,T0s)]) for k in jj]; fj=np.array([np.hypot(*g[int(np.argmax(f))]) for f in fk]); fg=np.array([f.max()-f[i0] for f in fk]); R=np.hypot(*g[j]); fE=np.array([(np.exp((f-f.max())/2/infl**2)[:,None]*ga).sum(0)/np.exp((f-f.max())/2/infl**2).sum() for f in fk])
    out.update(E=float(mE),N=float(mN),sE=float(fE[:,0].std()),sN=float(fE[:,1].std()),p=float((fg>=Go[j]-Go[i0]).mean())); 
    print(f"   free place: best E{g[j][0]:+.0f} N{g[j][1]:+.0f}\", mean E{mE:+.1f}+-{fE[:,0].std():.1f} N{mN:+.1f}+-{fE[:,1].std():.1f}\", gain over the listed star {Go[j]-Go[i0]:.1f}, reached by fakes on the listed star {np.mean(fg>=Go[j]-Go[i0]):.3f}",flush=True); (pickle.dump(out,open(f'{B}out/prf{no}.pkl','wb')) if save else None); return out,pr
if __name__=='__main__':
    for a in sys.argv[1:]:
        p=a.split(':')
        try: go(int(p[0]),float(p[1]) if len(p)>1 else 9.,float(p[2]) if len(p)>2 else 13.)
        except Exception as ex:
            import traceback; traceback.print_exc()
