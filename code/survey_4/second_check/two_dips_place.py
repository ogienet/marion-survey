"""where is the light lost?  loss image of each dip (every pixel: spline + pointing + box fitted together), compared with the star's own image:
 I = a*S(x-dx,y-dy), weighted with the pixel covariance of the same measurement at other times; errors from the same loss planted on the star at other times.
 bright stars: only pixels that never come near the full well and are not at the ends of overflow columns.
 also: sky level and single pixels (asteroid) at the time of the dip"""
from curves import *
from scipy.ndimage import shift as nshift
sys.modules['__main__'].Cv=Cv
def f0(x): return f'{x*1e6:.0f}'
def pixres(o,q,good):
    idx=q.idx[good]; Y=np.nan_to_num(o.g[idx].reshape(len(idx),-1)); A=q.A[good]; Q=bmat(A,q.pen); return idx,Y,Y-Q@(Q.T@Y),Q
def sums(t,R,Q,dur,tc):
    st=t-EXPO/2; n=len(t); CR=np.vstack([np.zeros(R.shape[1]),np.cumsum(R,0)]); CQ=np.vstack([np.zeros(Q.shape[1]),np.cumsum(Q,0)])
    def at(x): i=np.searchsorted(st,x,side='right')-1; p=np.where(i>=0,np.clip((x-st[np.clip(i,0,n-1)])/EXPO,0,1),0.); return np.clip(i,0,n-1),p
    i0,p0=at(tc-dur/2); i1,p1=at(tc+dur/2); N=CR[i1]+p1[:,None]*R[i1]-CR[i0]-p0[:,None]*R[i0]; q=CQ[i1]+p1[:,None]*Q[i1]-CQ[i0]-p0[:,None]*Q[i0]; S1=(i1+p1)-(i0+p0); return N,S1-p0*(1-p0)-p1*(1-p1)-(q*q).sum(1)
def run(i,extra=(),rad=float(os.environ.get('RAD','3.2')),verbose=True,curve='ROLL'):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)+[(x,l.dur,0) for x in extra]; res={}
    from pics import wcs
    for x in list(l.tt)+list(extra):
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c][curve]; good=q.good.copy()
        if good.mean()<0.9: good=R[c]['PLD'].good.copy()
        t0=q.t; idx,Y,Rr,Q=pixres(o,q,good); t=q.t[good]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; cx,cy=R[c]['meta']['cen']; rr=np.hypot(xx-cx,yy-cy); im=o.im0
        bright=o.kp<11.5
        use=o.val&(rr<(5.5 if o.kp<11.5 else rad)); hot=np.zeros((ny,nx),bool)
        if bright:
            mx=np.nanmax(np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0),0); hot=mx>1.1e5
            for a in np.where(hot.any(0))[0]:
                ys=np.where(im[:,a]>0.25*np.median(im[hot]))[0]; hot[max(0,ys.min()-2):ys.max()+3,a]=True
            use&=~hot
        u=use.ravel(); tc=np.array([x]); N,Dn=sums(t,Rr,Q,l.dur,tc); I=(-N[0]/Dn[0]); tt=np.arange(t[0]+0.2,t[-1]-0.2,max(l.dur/2,0.04)); tt=tt[~near(tt,D,l.dur/2+0.05)]; Nn,Dnn=sums(t,Rr,Q,l.dur,tt); ok=Dnn>0.5*full(l.dur); Z=-Nn[ok]/np.sqrt(Dnn[ok])[:,None]; NU=Z/np.sqrt(Dn[0])
        ap=np.nansum(np.where(o.val,NU.reshape(-1,ny,nx),0),(1,2)); g=np.abs(ap-np.median(ap))<5*1.4826*np.median(np.abs(ap-np.median(ap))); NU=NU[g]
        S=im.ravel()[u]; d=0.25; Tm=[S]
        for ddx,ddy in ((1,0),(0,1)): Tm.append(((nshift(im,(ddy*d,ddx*d),order=3,mode='nearest')-nshift(im,(-ddy*d,-ddx*d),order=3,mode='nearest'))/(2*d)).ravel()[u])
        Tm=np.array(Tm); V=NU[:,u]; C=np.cov(V.T); reg=0.02; Ci=np.linalg.inv((1-reg)*C+reg*np.diag(np.diag(C))+np.eye(len(C))*reg*np.median(np.diag(C)))
        H=Tm@Ci@Tm.T; Hi=np.linalg.inv(H)
        def fit(v): a=Hi@(Tm@Ci@v); return a[0],a[1]/a[0],a[2]/a[0]
        a0=(S@Ci@I[u])/(S@Ci@S); an=np.array([(S@Ci@v)/(S@Ci@S) for v in V]); ea=np.std(an)
        b=fit(I[u]); F=np.array([fit(v+max(a0,2*ea)*S) for v in V]); ex=1.4826*np.median(np.abs(F[:,1]-np.median(F[:,1]))); ey=1.4826*np.median(np.abs(F[:,2]-np.median(F[:,2]))); cv=np.cov(np.clip(F[:,1:]-np.median(F[:,1:],0),-4*np.array([ex,ey]),4*np.array([ex,ey])).T); off=np.array(b[1:]); chi=float(off@np.linalg.inv(cv)@off); 
        # plain light centre of the loss against that of the star (window), errors from planted losses
        w=(o.val&(rr<2.6)&~hot).ravel(); X=np.c_[xx.ravel(),yy.ravel()][w]; cs=(im.ravel()[w,None]*X).sum(0)/im.ravel()[w].sum(); cl=(I[w,None]*X).sum(0)/I[w].sum(); FC=np.array([((v[w]+a0*im.ravel()[w])[:,None]*X).sum(0)/(v[w]+a0*im.ravel()[w]).sum() for v in NU])-cs; ec=1.4826*np.median(np.abs(FC-np.median(FC,0)),0)
        # correlation of the loss image with the star's image
        W=wcs(o).wcs; M=np.array(W.pc)*np.array(W.cdelt)[:,None]*3600; sky=M@off; esky=np.sqrt(np.diag(M@cv@M.T))
        # sky level: box in the faint-pixel level and in the pipeline sky
        bk=np.nan_to_num(o.bkg[idx]); fb=np.nan_to_num(np.nanmedian(np.where(o.val,o.fb,np.nan)[idx].reshape(len(idx),-1),1)); BB=np.c_[bk,fb]; As=spl(t,1.0); Qs=bmat(As,np.zeros(As.shape[1])); RB=BB-Qs@(Qs.T@BB); NB,DB=sums(t,RB,Qs,l.dur,np.r_[x,tt]); zb=NB/np.sqrt(np.maximum(DB,1e-9))[:,None]; ab=NB[0]/DB[0]; zb=zb/np.std(np.clip(zb[1:],-6*1.4826*np.median(np.abs(zb[1:]),0),6*1.4826*np.median(np.abs(zb[1:]),0)),0); lossE=a0*im[o.val&(rr<3.2)].sum(); nap=int((o.val&(rr<3.2)).sum())
        # asteroid: pixels (smoothed over 3 exposures) that brighten within half a day of the dip, away from the core
        far=(o.val&(rr>1.5)&~hot).ravel(); Rs=Rr[:,far]; Rs=np.median([np.vstack([Rs[:1]*0,Rs[:-1]]),Rs,np.vstack([Rs[1:],Rs[:1]*0])],0); sn=1.4826*np.median(np.abs(Rs),0)+1e-9; k=np.abs(t-x)<l.dur/2+0.25; Zp=Rs[k]/sn; jm=np.unravel_index(np.argmax(Zp),Zp.shape); allmax=np.max(Rs/sn,1); pc=(allmax>=Zp.max()).mean()
        lossap=I[(o.val).ravel()].sum(); res[x]=dict(c=c,a=float(a0),ea=float(ea),dx=float(b[1]),dy=float(b[2]),ex=float(ex),ey=float(ey),chi=chi,sky=sky.tolist(),esky=esky.tolist(),cen=(cl-cs).tolist(),ecen=ec.tolist(),I=I.reshape(ny,nx),sd=NU.std(0).reshape(ny,nx),im=im,val=o.val,use=use,cx=cx,cy=cy,zb=zb[0].tolist(),ast=(float(Zp.max()),float(pc)),bright=bright)
        from scipy.stats import chi2 as c2
        print(f"{i} {l.e} C{c} {x:.2f}: on the star's image depth {f0(a0)}+-{f0(ea)} ({a0/ea:.1f}s, {use.sum()} px{', full-well columns left out' if bright else ''}); offset {b[1]:+.2f}+-{ex:.2f}, {b[2]:+.2f}+-{ey:.2f} px = {np.hypot(*off)*3.98:.1f}\" p {c2.sf(chi,2):.3f} (sky E{sky[0]:+.1f}+-{esky[0]:.1f} N{sky[1]:+.1f}+-{esky[1]:.1f}\"); light centre of the loss {cl[0]-cs[0]:+.2f}+-{ec[0]:.2f}, {cl[1]-cs[1]:+.2f}+-{ec[1]:.2f} px; sky left over {ab[0]:+.2f} e/s/px (z {zb[0,0]:+.1f}), pipeline sky {ab[1]:+.2f} (z {zb[0,1]:+.1f}), the dip is {lossE:.0f} e/s in {nap} px; brightest passing pixel {Zp.max():.1f}s (as high at {pc*100:.1f}% of all times)",flush=True)
    pickle.dump(res,open(f'{B}out/place_{i}.pkl','wb')); return res
if __name__=='__main__':
    for a in sys.argv[1:]:
        v=a.split(':'); 
        try: run(int(v[0]),[float(x) for x in v[1].split(',')] if len(v)>1 else ())
        except Exception as ex:
            import traceback; traceback.print_exc()
