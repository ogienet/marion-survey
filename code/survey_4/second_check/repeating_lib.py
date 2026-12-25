"""Independent K2 check. Own aperture photometry from target pixel files; joint LINEAR model
 y = trend(t) [cubic B-spline] + roll(s,t) [polynomials in roll position, with coefficients that change
 piecewise-linearly in time every ~5 d] + depth*template.
The dip is fitted together with trend and roll (so neither can eat it and no clock is favoured):
with Q an orthonormal basis of trend+roll:  N(tc)= s.(y-QQ'y) ,  D(tc)= s.s-|Q's|^2 , depth=-sum N/sum D
"""
import numpy as np, pandas as pd, os, warnings
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.ndimage import median_filter
warnings.filterwarnings('ignore')
B='/home/claude/skeptic/k2v/'
CAD=0.0204336
EXPO=0.0204336*0.98
BAD=1|2|4|8|16|32|64|256|4096|16384|32768|65536|524288|1048576
THR=524288|1048576|32
LIST=pd.read_csv(B+os.environ.get('K2LIST','list.csv'))
LIST['campaigns']=LIST.campaigns.astype(str)
CMAP={'11':[111,112],'11a':[111],'11b':[112],'10':[102]}
def camps(r):
    c=[y for x in str(r.campaigns).split('/') for y in CMAP.get(x.strip(),[int(x) if x.strip().isdigit() else 0])]
    return sorted(y for y in c if os.path.exists(f'{B}data/tpf/{int(r.epic)}-c{y:02d}.fits.gz') or os.path.exists(f'{B}out/CV_{int(r.epic)}.pkl') and y in HAVE.get(int(r.epic),[]))
import json as _j
HAVE={int(k):v for k,v in _j.load(open(B+'out/have.json')).items()} if os.path.exists(B+'out/have.json') else {}

class TPF: pass
def load_tpf(e,c):
    h=fits.open(f'{B}data/tpf/{e}-c{c:02d}.fits.gz')
    d=h[1].data; o=TPF(); o.e=e;o.c=c
    o.t=np.array(d['TIME'],float); o.cad=np.array(d['CADENCENO'],int); o.q=np.array(d['QUALITY'],int)
    f=np.array(d['FLUX'],float); o.bkgpipe=np.array(d['FLUX_BKG'],float)
    o.pc1=np.array(d['POS_CORR1'],float); o.pc2=np.array(d['POS_CORR2'],float)
    o.hdr=h[1].header; o.p=h[0].header; o.apmask=h[2].data
    bad=(BAD&~16384) if c==112 else BAD   # campaign 11 second part: flag 16384 is set on two thirds of all points of the last four days for every star, the light there is usable
    ok=np.isfinite(o.t)&((o.q&bad)==0)
    # valid pixels
    val=np.isfinite(f[ok]).mean(0)>0.95
    o.val=val; o.ok=ok&np.isfinite(f[:,val]).all(1)
    o.f=f; o.thr=((o.q&THR)>0)
    # own background: median of the faintest 30% of pixels (by time-median), cadence by cadence
    med=np.nanmedian(f[o.ok],0); med[~val]=np.nan
    lim=np.nanpercentile(med,30); faint=val&(med<=lim)
    o.faint=faint
    o.bkg=np.nanmedian(f[:,faint],1)
    # the pipeline already removed the sky; the leftover is slow: smooth it (running median 1 d) so that it adds no noise
    b=pd.Series(np.where(o.ok,o.bkg,np.nan)); o.bkgs=b.rolling(49,center=True,min_periods=5).median().interpolate(limit_direction='both').values
    o.g=f-o.bkgs[:,None,None]
    o.img=np.nanmedian(o.g[o.ok],0)
    if c==112:      # the last days of campaign 11 have no POS_CORR: fill it from the light centre of the stamp (linear relation, fitted where both exist)
        n0=np.isfinite(o.pc1)&np.isfinite(o.pc2); im=np.where(o.val,o.img,0); y0,x0=np.unravel_index(np.argmax(im),im.shape); yy,xx=np.mgrid[0:im.shape[0],0:im.shape[1]]; W=((yy-y0)**2+(xx-x0)**2<3.2**2)&o.val; F=np.where(W,np.nan_to_num(o.g),0); S=F.sum((1,2)); X=(F*xx).sum((1,2))/S; Y=(F*yy).sum((1,2))/S; m=n0&o.ok; tt=np.where(np.isfinite(o.t),o.t,0)-np.median(o.t[o.ok]); A=np.c_[np.ones(len(X)),X-np.median(X[m]),Y-np.median(Y[m]),(X-np.median(X[m]))**2,(Y-np.median(Y[m]))**2,(X-np.median(X[m]))*(Y-np.median(Y[m]))]
        for nm in ('pc1','pc2'):
            v=getattr(o,nm); g=m.copy()
            for _ in range(4): k=np.linalg.lstsq(A[g],v[g],rcond=None)[0]; r=v-A@k; sg=1.4826*np.nanmedian(np.abs(r[g])); g=m&(np.abs(r)<4*sg)
            u=v.copy(); fill=o.ok&~np.isfinite(v); u[fill]=(A@k)[fill]; setattr(o,nm,u); o.fill=(int(fill.sum()),float(sg))
    # wcs of flux column
    k=[i for i in range(1,20) if o.hdr.get(f'TTYPE{i}')=='FLUX'][0]
    from astropy.wcs import WCS
    w=WCS(naxis=2); H=o.hdr
    w.wcs.crpix=[H[f'1CRPX{k}'],H[f'2CRPX{k}']]; w.wcs.crval=[H[f'1CRVL{k}'] if f'1CRVL{k}' in H else H[f'11CRV{k}'],H[f'2CRVL{k}'] if f'2CRVL{k}' in H else H[f'12CRV{k}']]
    w.wcs.cdelt=[H[f'1CDLT{k}'],H[f'2CDLT{k}']]
    w.wcs.pc=[[H[f'11PC{k}'],H[f'12PC{k}']],[H[f'21PC{k}'],H[f'22PC{k}']]]
    w.wcs.ctype=['RA---TAN','DEC--TAN']; o.wcs=w
    return o

def roll_pos(o):
    """position along the roll arc from POS_CORR (pixels), sign arbitrary; and cross-arc"""
    g=o.ok&np.isfinite(o.pc1)&np.isfinite(o.pc2)
    x=o.pc1.copy(); y=o.pc2.copy()
    # remove slow drift (running median ~3 d) before PCA so that the roll direction dominates
    X=np.c_[x[g],y[g]]; mt=np.c_[median_filter(X[:,0],147,mode='nearest'),median_filter(X[:,1],147,mode='nearest')]
    u,s,v=np.linalg.svd(X-mt-np.mean(X-mt,0),full_matrices=False)
    a=(np.c_[x,y]-np.nanmean(X,0))@v[0]; b=(np.c_[x,y]-np.nanmean(X,0))@v[1]
    o.s=a; o.b=b; o.v=v; o.g0=g
    return a,b

def spline_basis(t,dt):
    t0,t1=t.min()-1e-6,t.max()+1e-6
    n=max(2,int(np.round((t1-t0)/dt))); kn=np.linspace(t0,t1,n+1)
    # break the spline at data gaps longer than 1.0 d: handled by dropping empty columns
    T=np.r_[[t0]*3,kn,[t1]*3]
    M=BSpline.design_matrix(t,T,3).toarray()
    return M[:,np.abs(M).sum(0)>0.05]

def hats(t,dt):
    t0,t1=t.min(),t.max(); n=max(1,int(np.round((t1-t0)/dt))); kn=np.linspace(t0,t1,n+1)
    H=np.zeros((len(t),n+1))
    for i in range(n+1):
        e=np.zeros(n+1); e[i]=1; H[:,i]=np.interp(t,kn,e)
    return H

def harm(t,prots,win=9.0,pmin=0.16):
    M=[]
    if not prots: return M
    H=hats(t,win)
    for P in prots:
        h=1
        while P/h>=pmin and h<=8:
            a=2*np.pi*h*(t-t[0])/P; M+= [H*np.cos(a)[:,None],H*np.sin(a)[:,None]]; h+=1
    return M
def design(t,dt,s=None,b=None,win=5.0,deg=4,prots=(),hwin=9.0):
    M=[spline_basis(t,dt)]+harm(t,prots,hwin)
    if s is not None:
        H=hats(t,win); 
        sc=(s-np.median(s))/(np.percentile(np.abs(s-np.median(s)),99)+1e-9); sc=np.clip(sc,-1.6,1.6)
        bc=(b-np.median(b))/(np.percentile(np.abs(b-np.median(b)),99)+1e-9); bc=np.clip(bc,-1.6,1.6)
        P=np.polynomial.legendre.legvander(sc/1.6,deg)[:,1:]
        for k in range(P.shape[1]): M.append(H*P[:,k:k+1])
        M.append(H*bc[:,None])
    return np.hstack(M)

def orth(A,tol=1e-9):
    """orthonormal basis via eigen-decomposition of the normal matrix (fast)"""
    A=A/np.sqrt((A**2).sum(0)+1e-30); w,V=np.linalg.eigh(A.T@A); k=w>tol*w[-1]
    Q=A@(V[:,k]/np.sqrt(w[k]))
    return Q

def robust_fit(y,A,keep=None,nit=5,up=4.0,dn=4.5):
    """iterative clip, blind to any claimed clock: flares/upward outliers >up sigma, downward only if isolated single cadence"""
    n=len(y); g=np.ones(n,bool) if keep is None else keep.copy()
    for it in range(nit):
        Ag=A[g]; M=Ag.T@Ag; M[np.diag_indices_from(M)]+=1e-9*np.trace(M)/len(M)
        coef=np.linalg.solve(M,Ag.T@y[g]); r=y-A@coef
        sg=1.4826*np.median(np.abs(r[g]-np.median(r[g])))
        bad=r>up*sg
        L=np.r_[0,r[:-1]]; R=np.r_[r[1:],0]
        bad|=(r>2.5*sg)&(np.r_[False,bad[:-1]]|np.r_[bad[1:],False])
        bad|=(r<-dn*sg)&(L>-1.5*sg)&(R>-1.5*sg)
        g2=~bad if keep is None else keep&~bad
        same=(g2!=g).sum()<=1; g=g2
        if same: break
    return g,sg,r

class LC: pass
def prep(t,y,A,dur,name='',keep=None,step=0.005,up=4.0,dn=4.5):
    """make single-event numerators/denominators on a fine grid of centre times"""
    o=LC(); o.name=name; o.dur=dur
    med=np.median(y); y=y/med-1; o.med=med
    g,sg,r=robust_fit(y,A,keep,up=up,dn=dn); o.good=g; o.sg=sg
    Q=orth(A[g]); yr=y[g]-Q@(Q.T@y[g]); o.t=t[g]; o.y=y[g]; o.r=yr; o.Q=Q; o.nclip=int((~g).sum())
    # noise: std of residual with dof
    o.tc,o.N,o.D,o.full=ses(o.t,yr,Q,dur,step); o.step=step
    ok=o.D>0.5*o.full
    z=(o.N/np.sqrt(np.maximum(o.D,1e-9)))[ok]; o.seff=1.4826*np.median(np.abs(z-np.median(z)))
    o.zstd=np.std(z)
    return o

def tmpl(t,tc,dur):
    """fraction of each exposure inside the box [tc-dur/2,tc+dur/2]"""
    lo=np.maximum(t-EXPO/2,tc-dur/2); hi=np.minimum(t+EXPO/2,tc+dur/2)
    return np.clip(hi-lo,0,None)/EXPO

def ses(t,r,Q,dur,step):
    tc=np.arange(t[0]-0.1,t[-1]+0.1,step); hw=dur/2+EXPO/2
    i0=np.searchsorted(t,tc-hw); i1=np.searchsorted(t,tc+hw)
    N=np.zeros(len(tc)); D=np.zeros(len(tc)); m=(i1-i0).max()
    idx=i0[:,None]+np.arange(m); inb=(idx<i1[:,None]); idc=np.clip(idx,0,len(t)-1)
    s=np.where(inb,tmpl(t[idc],tc[:,None],dur),0.)
    N=(s*r[idc]).sum(1)
    q=np.zeros((len(tc),Q.shape[1]))
    for j in range(m): q+=s[:,j:j+1]*Q[idc[:,j]]
    D=(s*s).sum(1)-(q*q).sum(1)
    # full expectation of s.s if no cadence missing
    ph=np.linspace(0,CAD,20,endpoint=False); full=np.mean([ (tmpl(np.arange(-60,61)*CAD+p,0.,dur)**2).sum() for p in ph])
    return tc,N,D,full

def events(P,T0,t0,t1):
    k=np.arange(np.ceil((t0-T0)/P-1e-9),np.floor((t1-T0)/P+1e-9)+1); return k.astype(int),T0+k*P

def clock(lcs,P,T0,minfrac=0.25):
    """combined depth (fraction, positive = dimming) of clock over list of LCs, with formal error"""
    num=0.;den=0.;ev=[]
    for o in lcs:
        k,tk=events(P,T0,o.tc[0],o.tc[-1]); i=np.round((tk-o.tc[0])/o.step).astype(int); i=np.clip(i,0,len(o.tc)-1)
        ok=o.D[i]>minfrac*o.full
        num+=(o.N[i][ok]).sum()/o.seff**2; den+=o.D[i][ok].sum()/o.seff**2
        for a,b,j,q in zip(k,tk,i,ok):
            if q: ev.append((o.name,int(a),float(b),-o.N[j]/o.D[j],o.seff/np.sqrt(o.D[j]),o.D[j]/o.full))
    if den==0: return np.nan,np.nan,ev
    return -num/den,1/np.sqrt(den),ev

def clock_fast(lcs,P,T0s,minfrac=0.25):
    """vector over T0s, same P : depth, formal err"""
    T0s=np.atleast_1d(T0s); num=np.zeros(len(T0s)); den=np.zeros(len(T0s)); n=np.zeros(len(T0s),int)
    for o in lcs:
        a,b=o.tc[0],o.tc[-1]
        k=np.arange(np.floor((a-T0s.max())/P)-1,np.ceil((b-T0s.min())/P)+2)
        T=T0s[:,None]+k*P; i=np.round((T-a)/o.step).astype(int); inb=(i>=0)&(i<len(o.tc)); i=np.clip(i,0,len(o.tc)-1)
        ok=inb&(o.D[i]>minfrac*o.full)
        num+=np.where(ok,o.N[i],0).sum(1)/o.seff**2; den+=np.where(ok,o.D[i],0).sum(1)/o.seff**2; n+=ok.sum(1)
    with np.errstate(all='ignore'): return -num/den,1/np.sqrt(den),n

SAT=1.5e5   # e/s; the full well of these long cadences shows up at 1.75e5 to 2.0e5
def satcols(o):
    """columns with a pixel that came near the full well at any good time"""
    mx=np.nanmax(np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0),0); return np.where((np.where(o.val,mx,0)>SAT).any(0))[0]
def aperture(o,cx,cy,r):
    ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]
    if r>=100:
        fr=aperture(o,cx,cy,r-100); im=np.where(o.val,o.img,0); lim=max(0.0015*im.max(),30.); y0=int(round(cy))
        for c in satcols(o):
            for x in (c-1,c,c+1):
                if not 0<=x<nx or abs(x-cx)>r-100+0.5: continue
                for st in (1,-1):
                    y=y0
                    while 0<=y<ny and im[y,x]>lim: fr[y,x]=1; y+=st
        fr[~o.val]=0; return fr
    # soft edge: fraction of pixel within r (sampled)
    ss=(np.arange(5)-2)/5.; fr=np.zeros((ny,nx))
    for dx in ss:
        for dy in ss: fr+=((xx+dx-cx)**2+(yy+dy-cy)**2<=r*r)
    fr=(fr/25.>0.5).astype(float); fr[~o.val]=0
    return fr

def others(sigs,i,ex=()):
    """clocks to cut out when line i is tested: all others on the star, but never one that sits on the dips of line i itself (same signal at a multiple of the period)"""
    P,T0,d=sigs[i]; out=[]
    for j,(P2,T2,d2) in enumerate(list(sigs)+list(ex)):
        if j==i: continue
        k=np.arange(-40,41); a=T0+k*P; ph=np.abs((a-T2+P2/2)%P2-P2/2); near=np.abs(a-T0)<90; b=T2+np.arange(-400,401)*P2; b=b[np.abs(b-T0)<90]; ph2=np.abs((b-T0+P/2)%P-P/2)
        if (ph[near]<0.5*(d+d2)/1.0*0.8).mean()>0.45 or (len(b) and (ph2<0.4*(d+d2)).mean()>0.45): continue
        out.append((P2,T2,d2))
    return out

import json
CUTF=B+'out/cut.json'
class _C(dict):
    def __missing__(s,k): raise KeyError(f'no cut list for line {k} yet')
CUT=_C({int(k):[tuple(a) for a in v] for k,v in json.load(open(CUTF)).items()}) if os.path.exists(CUTF) else _C()
