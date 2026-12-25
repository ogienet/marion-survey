"""own light curves from the pixels, two independent corrections, every setting chosen blind (smallest scatter of box depths of the listed length, away from the listed dips):
 PLD : aperture sum ~ spline + shares of light in the pixels (1st order, 2nd order, slowly changing in time, ridge)
 ROLL: aperture sum ~ spline + polynomials of the pointing (POS_CORR along and across the roll arc, slowly changing in time)
The listed dips are masked while settings, clipping and correction are trained; a dip is measured by a joint fit (box + everything else).
Published curves K2SFF and EVEREST go through the same measurement (spline + box)."""
import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from base import *
from scipy.interpolate import BSpline
from scipy.ndimage import median_filter
def spl(t,dt):
    t0,t1=t.min()-1e-6,t.max()+1e-6; n=max(2,int(np.round((t1-t0)/dt))); kn=np.linspace(t0,t1,n+1); T=np.r_[[t0]*3,kn,[t1]*3]; M=BSpline.design_matrix(t,T,3).toarray(); return M[:,np.abs(M).sum(0)>0.05]
def hats(t,n):
    kn=np.linspace(t.min(),t.max(),n+1); H=np.zeros((len(t),n+1))
    for i in range(n+1): e=np.zeros(n+1); e[i]=1; H[:,i]=np.interp(t,kn,e)
    return H
def near(t,D,pad=0.0,f=1.0):
    m=np.zeros(len(t),bool)
    for x in D: m|=np.abs(t-x[0])<f*x[1]/2+pad
    return m
def bmat(A,pen):
    M=A.T@A; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); Lc=np.linalg.cholesky(M); import scipy.linalg as sl; return sl.solve_triangular(Lc,A.T,lower=True).T
def tmpl(t,tc,dur):
    lo=np.maximum(t-EXPO/2,tc-dur/2); hi=np.minimum(t+EXPO/2,tc+dur/2); return np.clip(hi-lo,0,None)/EXPO
_F={}
def full(dur):
    k=round(dur,5)
    if k not in _F: _F[k]=np.mean([(tmpl(np.arange(-90,91)*CAD+p,0.,dur)**2).sum() for p in np.linspace(0,CAD,20,endpoint=False)])
    return _F[k]
def ses(t,r,Q,dur,tc):
    """box of length dur at every tc: N=s.r, D=s.s-|Q's|^2 (each exposure counted by its share inside)"""
    st=t-EXPO/2; n=len(t); C=np.vstack([np.zeros(Q.shape[1]),np.cumsum(Q,0)]); R=np.r_[0,np.cumsum(r)]
    def at(x):
        i=np.searchsorted(st,x,side='right')-1; p=np.where(i>=0,np.clip((x-st[np.clip(i,0,n-1)])/EXPO,0,1),0.); return np.clip(i,0,n-1),p
    i0,p0=at(tc-dur/2); i1,p1=at(tc+dur/2); N=(R[i1]+p1*r[i1])-(R[i0]+p0*r[i0]); S1=(i1+p1)-(i0+p0); S2=S1-p0*(1-p0)-p1*(1-p1)
    q=C[i1]+p1[:,None]*Q[i1]-C[i0]-p0[:,None]*Q[i0]; return N,S2-(q*q).sum(1)
def clip(y,A,pen,mask,up=4.,dn=6.,nit=6):
    """points left out: brightenings, lone deep points; listed dips are out of the training here"""
    g=~mask; g0=g.copy()
    for _ in range(nit):
        Ag=A[g]; M=Ag.T@Ag; M[np.diag_indices_from(M)]+=pen+1e-9*np.trace(M)/len(M); r=y-A@np.linalg.solve(M,Ag.T@y[g]); v=r[g]; sg=1.4826*np.median(np.abs(v-np.median(v)))
        a=np.r_[0,r[:-1]]; b=np.r_[r[1:],0]; bad=r>up*sg; bad|=(r>2.5*sg)&(np.r_[False,bad[:-1]]|np.r_[bad[1:],False]); bad|=(r<-dn*sg)&(a>-1.5*sg)&(b>-1.5*sg); bad|=np.abs(r)>60*sg
        g2=g0&~bad
        if (g2!=g).sum()<=1: g=g2; break
        g=g2
    # inside listed dips a point is left out only if it stands far off its neighbours
    keep=g.copy()
    for i in np.where(mask)[0]:
        n=[j for j in (i-2,i-1,i+1,i+2) if 0<=j<len(r)]; keep[i]=abs(r[i]-np.median(r[n]))<8*sg
    return keep,sg,r
class Cv: pass
def scat(t,y,A,pen,g,dur,D,step=0.02):
    Q=bmat(A[g],pen); r=y[g]-Q@(Q.T@y[g]); tc=np.arange(t[0],t[-1],step); N,Dn=ses(t[g],r,Q,dur,tc); ok=(Dn>0.4*full(dur))&~near(tc,D,dur/2+.04)
    if ok.sum()<60: return 9e9
    d=-(N/np.maximum(Dn,1e-9))[ok]; return 1.4826*np.median(np.abs(d-np.median(d)))
def dtset(dur): return (0.5,0.75,1.0,1.5) if dur<0.16 else (0.75,1.0,1.5,2.0) if dur<0.3 else (1.25,1.75,2.5,3.5) if dur<0.45 else (1.75,2.5,3.5)
def satc(o): mx=np.nanmax(np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0),0); return np.where((np.where(o.val,mx,0)>1.4e5).any(0))[0]
def aper(o,cx,cy,r):
    if r>=99: return o.val.astype(float)
    if r>=97:      # all connected pixels that hold light of the star, overflow columns included
        from scipy.ndimage import label
        k=o.val&(o.im0>(0.0004 if r>=98 else 0.0015)*o.im0.sum()); lb,n=label(k); j=lb[int(np.clip(round(cy),0,o.img.shape[0]-1)),int(np.clip(round(cx),0,o.img.shape[1]-1))]; return (lb==j).astype(float) if j else o.val.astype(float)
    yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; fr=np.zeros(o.img.shape); ss=(np.arange(5)-2)/5.
    for dx in ss:
        for dy in ss: fr+=((xx+dx-cx)**2+(yy+dy-cy)**2<=r*r)
    fr=(fr/25>0.5).astype(float); fr[~o.val]=0; return fr
def center(o,x0,y0,rr=2.0):
    yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; cx,cy=x0,y0
    for _ in range(4): w=np.where((xx-cx)**2+(yy-cy)**2<=rr**2,np.clip(o.im0,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
    if np.hypot(cx-x0,cy-y0)>1.6: cx,cy=x0,y0
    return cx,cy
def roll(o):
    g=o.ok&np.isfinite(o.pc1)&np.isfinite(o.pc2); X=np.c_[o.pc1[g],o.pc2[g]]; mt=np.c_[median_filter(X[:,0],147,mode='nearest'),median_filter(X[:,1],147,mode='nearest')]
    u,s,v=np.linalg.svd(X-mt-np.mean(X-mt,0),full_matrices=False); Z=np.c_[o.pc1,o.pc2]-np.nanmean(X,0); o.s=Z@v[0]; o.b=Z@v[1]; o.v=v; o.g0=g
def rolldes(t,s,b,nh,deg):
    sc=np.clip((s-np.median(s))/(np.percentile(np.abs(s-np.median(s)),99)+1e-9),-1.6,1.6); bc=np.clip((b-np.median(b))/(np.percentile(np.abs(b-np.median(b)),99)+1e-9),-1.6,1.6)
    H=hats(t,nh); P=np.polynomial.legendre.legvander(sc/1.6,deg)[:,1:]; return np.hstack([H*P[:,k:k+1] for k in range(deg)]+[H*bc[:,None]])
def plddes(o,ap,g,nh,n1=24,n2=14):
    cc=satc(o); m=ap>0; mm=m.copy(); mm[:,cc]=False; X=np.nan_to_num(o.g[g][:,mm]); 
    if len(cc): X=np.hstack([X]+[np.nansum(np.where(m[:,c],o.g[g][:,:,c],0),1)[:,None] for c in cc if m[:,c].any()])
    tot=X.sum(1); F=X/tot[:,None]; k=np.median(F,0)>0.0015; F=F[:,k]; F=F-F.mean(0); u,s,_=np.linalg.svd(F,full_matrices=False); n=min(n1,(s>1e-9*s[0]).sum()); u1=u[:,:n]*np.sqrt(len(F))
    i,j=np.triu_indices(min(9,n)); f2=u1[:,i]*u1[:,j]; f2=f2-f2.mean(0); w=s[i]*s[j]; w=w/w.max(); v,_,_=np.linalg.svd(f2*np.sqrt(w),full_matrices=False); u2=v[:,:n2]*np.sqrt(len(F)); H=hats(o.t[g],nh); H2=hats(o.t[g],max(1,nh//2))
    # weight of the prior: components that carry more of the motion are free, weak ones are held back
    s1=s[:n]/s[0]; return np.hstack([H*u1[:,a:a+1] for a in range(n)]),np.repeat(1/np.clip(s1,0.02,1),H.shape[1]),np.hstack([H2*u2[:,a:a+1] for a in range(u2.shape[1])])
def own(e,c,dur,D,o=None,tx=None,verbose=True,aps=None):
    o=o or load(e,c); roll(o); g=o.g0; t=o.t[g]; mask=near(t,D,0.02); yy=None; from pics import wcs
    px=wcs(o).all_world2pix([[o.p['RA_OBJ'],o.p['DEC_OBJ']]],0)[0]; cx,cy=center(o,*px); o.cen=(cx,cy); o.px=px
    bright=o.kp<11.5
    cand=aps or ((99.,98.,97.) if bright else (1.5,2.,2.6,3.3,4.2,5.2)+((99.,) if e!=211514919 else ()))
    out={}; dts=dtset(dur); nd=max(2,int(round((t[-1]-t[0])/12.)))
    for kind in ('PLD','ROLL'):
        best=None; rlist=[]
        for r in cand:
            ap=aper(o,cx,cy,r)
            if ap.sum()<4: continue
            y=np.nansum(o.g[g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; b1=None; bk=(o.bkg-o.bkgs)[g]; bk=np.clip(bk/(1.4826*np.median(np.abs(bk))+1e-9),-8,8)[:,None]
            if kind=='PLD': A1,w1,A2=plddes(o,ap,g,nd)
            for dt in (dts if best is None else (best[2],)):
                S=spl(t,dt)
                if kind=='PLD': opts=[('l',l) for l in (1e-3,1e-2,1e-1,1.,10.)]
                else: opts=[('d',(n,d)) for n,d in ((4*nd//3,3),(2*nd,4),(3*nd,3),(3*nd,5))]
                for nm,x in opts:
                    if kind=='PLD': A=np.hstack([S,bk,A1,A2]); pen=np.r_[np.zeros(S.shape[1]+1),x*w1,np.full(A2.shape[1],8*x)]
                    else: A=np.hstack([S,bk,rolldes(t,o.s[g],o.b[g],*x)]); pen=np.zeros(A.shape[1])
                    gd,sg,_=clip(y,A,pen,mask); s=scat(t,y,A,pen,gd&~mask,dur,D)
                    if b1 is None or s<b1: b1=s
                    if best is None or s<best[0]: best=(s,r,dt,x,y,A,pen,gd,sg,med,int(ap.sum()))
            rlist.append((r,b1))
        # second look at the spline step for the chosen aperture
        q=Cv(); q.kind=kind; q.e=e; q.c=c; q.t=t; q.scat,q.r,q.dt,q.x,q.y,q.A,q.pen,q.good,q.sg,q.med,q.npix=best; q.mask=mask; q.rl=rlist; q.idx=np.where(g)[0]; out[kind]=q
    return o,out
def ext(t,y,e,c,dur,D,kind,**k):
    med=np.median(y); y=y/med-1; mask=near(t,D,0.02); best=None
    for dt in dtset(dur):
        A=spl(t,dt); pen=np.zeros(A.shape[1]); gd,sg,_=clip(y,A,pen,mask); s=scat(t,y,A,pen,gd&~mask,dur,D)
        if best is None or s<best[0]: best=(s,dt,A,pen,gd,sg)
    q=Cv(); q.kind=kind; q.e=e; q.c=c; q.t=t; q.y=y; q.med=med; q.scat,q.dt,q.A,q.pen,q.good,q.sg=best; q.mask=mask
    for a,b in k.items(): setattr(q,a,b)
    return q
def published(e,c,dur,D):
    out={}; h=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits'); al=[]
    for x in range(1,22):
        try:
            d=h[x].data; g=(d['MOVING']==0)&np.isfinite(d['FCOR'])&np.isfinite(d['T']); t=np.array(d['T'][g],float); y=np.array(d['FCOR'][g],float); npx=h[x].header.get('NPIXSAP') or 0
            if not np.median(y)>0: continue
            med=np.median(y); yy=y/med-1; A=spl(t,dtset(dur)[1]); pen=np.zeros(A.shape[1]); m=near(t,D,0.02); gd,sg,_=clip(yy,A,pen,m); al.append((scat(t,yy,A,pen,gd&~m,dur,D),x,t,y,npx))
        except Exception as ex: pass
    b=[a for a in al if a[1]==1]; al.sort(key=lambda a:a[0])
    out['SFF']=ext(al[0][2],al[0][3],e,c,dur,D,'SFF',ext=al[0][1],npix=al[0][4])
    if b: out['SFF1']=ext(b[0][2],b[0][3],e,c,dur,D,'SFF1',ext=1,npix=b[0][4])
    # K2SFF works with an aperture; the raw flux (before correction) of the same aperture is kept for a look
    fn=f'{B}data/eve/{e}-c{c:02d}.fits'
    if os.path.exists(fn):
        h=fits.open(fn); d=h[1].data; t=np.array(d['TIME'],float); y=np.array(d['FLUX'],float); q0=np.array(d['QUALITY'],np.int64); k=np.isfinite(t)&np.isfinite(y)&((q0&(BAD&((1<<21)-1)))==0)&(y!=0); out['EVE']=ext(t[k],y[k],e,c,dur,D,'EVE')
    return out
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [l.id for l in LINES]; T0=time.time()
    for i in want:
        l=line(i); D=dips_of(l.e); R={}
        for c in l.camps:
            o,q=own(l.e,c,l.dur,D); q.update(published(l.e,c,l.dur,D)); 
            for k in q: q[k].thr=np.sort(o.t[o.thr&np.isfinite(o.t)])
            q['meta']=dict(kp=o.kp,ch=o.ch,cen=o.cen,px=o.px,ap=None); R[c]=q
            print(i,l.e,f'c{c}',f'dur {l.dur*24:.1f}h',' '.join(f"{k}:{v.scat*1e6:.0f}(dt{v.dt}"+(f",r{v.r:.4g},{v.x}" if hasattr(v,'r') else f",ext{v.ext}" if hasattr(v,'ext') else '')+f",pt{v.sg*1e6:.0f},out{int((~v.good).sum())})" for k,v in q.items() if k!='meta'),'%.0fs'%(time.time()-T0),flush=True)
        pickle.dump(R,open(f'{B}out/cv_{i}.pkl','wb'))
