# Kepler field: where on the sky does the light go missing? difference images from the pixel files of every quarter
import sys,os,io,re,gzip,time,numpy as np,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import shift as nshift
import warnings; warnings.filterwarnings('ignore'); LIM=None; S='https://stpubdata.s3.amazonaws.com/'; C='/home/claude/marion/kep/tpf/'; os.makedirs(C,exist_ok=True)
def keys(k):
    b=K.get(S+f'?list-type=2&prefix=kepler/public/target_pixel_files/{k[:4]}/{k}/'); return [] if b is None else [x for x in re.findall(r'<Key>([^<]+)</Key>',b.decode()) if 'lpd-targ' in x]
def load(u):
    f=C+os.path.basename(u)
    if not os.path.exists(f):
        b=K.get(S+u); 
        if b is None: return None
        open(f+'.t','wb').write(b); os.replace(f+'.t',f)
    h=fits.open(f); d=h[1].data; w=WCS(h[2].header); t=np.array(d['TIME'],'f8'); F=np.array(d['FLUX'],'f8'); q=np.array(d['QUALITY']); ap=(np.array(h[2].data)&2)>0; got=(np.array(h[2].data)&1)>0; return dict(t=t,F=F,q=q,ap=ap,got=got,w=w,quarter=h[0].header.get('QUARTER'),ra=h[0].header['RA_OBJ'],dec=h[0].header['DEC_OBJ'])
def quarter(r,P,T0,du):
    t,F=r['t'],r['F']; g=np.isfinite(t)&((r['q']&~(1<<7|1<<11|1<<13|1<<9))==0)&np.isfinite(F[:,r['ap']]).all(1); 
    if g.sum()<200: return None
    A=0;V=0;n=0;ev=[]; O=0
    for c in np.arange(np.ceil((np.nanmin(t[g])-T0)/P),np.floor((np.nanmax(t[g])-T0)/P)+1):
        tc=T0+c*P; x=t-tc; i=g&(np.abs(x)<max(.4*du,.0103)); lo=.62*du+.0205; w_=max(2*du,.3); a=g&(x<-lo)&(x>-lo-w_); b=g&(x>lo)&(x<lo+w_)
        if i.sum()<1 or a.sum()<4 or b.sum()<4: continue
        o=a|b; X=np.c_[np.ones(o.sum()),x[o]]; H=np.linalg.pinv(X); Y=np.nan_to_num(F[o].reshape(o.sum(),-1)); co=H@Y; res=Y-X@co; s2=res.var(0)*o.sum()/max(o.sum()-2,1); p=np.c_[np.ones(i.sum()),x[i]]@co; D=(p-np.nan_to_num(F[i].reshape(i.sum(),-1))).mean(0); v=s2*(1/i.sum()+1/o.sum()); wt=i.sum(); m0=p.mean(0); apf=r['ap'].ravel(); f0=m0[apf].sum(); y=Y[:,apf].sum(1); sg=np.std(y-X@(H@y))*np.sqrt(1/i.sum()+1/o.sum())
        if LIM and (abs(D[apf].sum()/f0)>LIM or sg/f0>LIM): continue
        ev.append((int(c),float(tc),float(D[apf].sum()/f0),float(sg/f0))); A=A+wt*D; V=V+wt**2*v; O=O+wt*m0; n+=wt
    if not n: return None
    sh=r['ap'].shape; return dict(D=(A/n).reshape(sh),V=(V/n**2).reshape(sh),O=(O/n).reshape(sh),ev=ev,got=r['got'],w=r['w'],ap=r['ap'],q=r['quarter'],ra=r['ra'],dec=r['dec'])
def vet(kic,P,T0,du,near=(),R=8.,step=.4):
    k=f'{kic:09d}'; ks=keys(k)
    with cf.ThreadPoolExecutor(8) as ex: L=[x for x in ex.map(load,ks) if x is not None]
    Q=[q for q in (quarter(r,P,T0,du/24) for r in L) if q is not None]; ev=[e for q in Q for e in q['ev']]
    if not Q: return None
    d=np.array([e[2] for e in ev]); s=np.array([e[3] for e in ev]); dep=(d/s**2).sum()/(1/s**2).sum(); err=1/np.sqrt((1/s**2).sum()); chi=((d-dep)**2/s**2).sum()/max(len(d)-1,1)
    g=np.arange(-R,R+.01,step); Z=np.zeros((len(g),len(g))); Zn=np.zeros(len(near)); amp=[]
    for q in Q:
        c=q['w'].wcs.cd if q['w'].wcs.has_cd() else np.diag(q['w'].wcs.cdelt)@q['w'].wcs.get_pc(); J=np.linalg.inv(c*3600); m=q['got']&np.isfinite(q['O'])&(q['V']>0); O=np.nan_to_num(q['O']); bg=np.percentile(O[m],15); O=np.clip(O-bg,0,None); O[~m]=0; fl=np.median(q['V'][m]); W=1/(q['V'][m]+.1*fl); y=q['D'][m]
        def fit(da,dd):
            dx,dy=J@np.array([da,dd]); M=nshift(O,(dy,dx),order=1,mode='constant')[m]; X=np.c_[M,np.ones(m.sum())]; A=X.T@(X*W[:,None]); b=X.T@(y*W); a=np.linalg.solve(A+1e-12*np.eye(2),b); a0=max(a[0],0); r=y-a0*M; mu=(r*W).sum()/W.sum(); return ((r-mu)**2*W).sum()
        Z+=np.array([[fit(da,dd) for da in g] for dd in g]); Zn+=np.array([fit(a,b) for a,b in near]) if len(near) else 0
    j=np.unravel_index(Z.argmin(),Z.shape); c0=Z[len(g)//2,len(g)//2]; X,Y=np.meshgrid(g,g); w=np.exp(-.5*(Z-Z.min())); w/=w.sum(); mx,my=(w*X).sum(),(w*Y).sum(); ex_,ey=np.sqrt((w*(X-mx)**2).sum()),np.sqrt((w*(Y-my)**2).sum())
    return dict(kic=kic,nq=len(Q),nev=len(ev),depth=dep*1e6,err=err*1e6,snr=dep/err,chi=chi,dra=mx,ddec=my,ex=ex_,ey=ey,dchi0=float(c0-Z.min()),dnear=[float(z-c0) for z in Zn],ev=ev)
