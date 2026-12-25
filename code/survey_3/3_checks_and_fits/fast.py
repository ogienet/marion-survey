# fast version: hyperparameters from 500 cadences, solution in segments of about 25 days, whole real transits masked, whole fake transits left out for the errors
import sys,os,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); import vetpix as V,phot,loc,k2lc as K,cen,cenall,npld,gppld
from tpfvet import tmpl,pixmodel; from scipy.linalg import cho_factor,cho_solve; from scipy.optimize import minimize,least_squares; EXP=0.0204335981; W=V.W; O=W+'out/fast/'; os.makedirs(O,exist_ok=True)
class S_:
    """kind 'f' (flux with pixel fractions Z) or 'c' (centroid with the motion M of other stars)"""
    def __init__(s,t,y,Z,train,kind,prot=None):
        s.t=t;s.kind=kind;s.Z=Z;s.prot=prot; s.sc=1. if kind=='f' else 1.4826*np.median(np.abs(y-np.median(y))); s.y=y if kind=='f' else (y-np.median(y))/s.sc; s.train=train&(np.abs(s.y)<(.5 if kind=='f' else 12)); s.w0=1.4826*np.median(np.abs(np.diff(s.y)))/1.414
    def parts(s,a,b): D=np.abs(s.t[a][:,None]-s.t[b][None,:]); G=s.Z[a]@s.Z[b].T; return D,(G/s.Z.shape[1] if s.kind=='f' else (G,np.maximum((s.Z[a]**2).sum(1)[:,None]+(s.Z[b]**2).sum(1)[None,:]-2*G,0)))
    def kern(s,x,D,G):
        r=np.sqrt(3)*D/np.exp(x[1]); k=np.exp(2*x[0])*(1+r)*np.exp(-r); m=np.exp(-.5*(D/np.exp(x[5]))**2)
        if s.kind=='f': k+=m*G*(np.exp(2*x[2])+G*(np.exp(2*x[3])+G*np.exp(2*x[4])))+1e-2
        else: k+=m*(np.exp(2*x[2])*G[0]+np.exp(2*x[3]-.5*G[1]/np.exp(2*x[4])))+1.
        if s.prot: k+=np.exp(2*x[7])*np.exp(-2*np.sin(np.pi*D/s.prot)**2/np.exp(2*x[8])-.5*(D/12.)**2)
        return k
    def tune(s,nsub=500,maxfev=95):
        i=np.where(s.train)[0]; k=max(1,len(i)//nsub); i=np.concatenate([i[j:j+24] for j in range(0,len(i),24*k)]) if k>1 else i; st=np.log(np.std(s.y[i])+1e-6); lw=np.log(max(s.w0*.6,1e-5)); x=np.array([st-1.5,1.9,st+1.2,st+.7,st-1.5,3.2,lw] if s.kind=='f' else [-3.,1.8,-1.,.3,0.,3.6,min(lw,-2.5)]); 
        if s.prot: x=np.r_[x,st-.3,np.log(.5)]
        for q in range(2):
            D,G=s.parts(i,i); yi=s.y[i]; e=np.diag_indices(len(i))
            def nll(x):
                A=s.kern(x,D,G); A[e]+=np.exp(2*x[6])+1e-10
                try: c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True)
                except Exception: return 1e25
                a=cho_solve(c,yi,check_finite=False); return .5*yi@a+np.log(np.diag(c[0])).sum()+.5*(x[1]-1.2)**2+.5*((x[5]-2.5)/.9)**2+(.5*(x[4]/1.2)**2 if s.kind=='c' else 0)
            n=len(x); o=minimize(nll,x,method='Nelder-Mead',options=dict(maxfev=maxfev,initial_simplex=np.vstack([x]+[x+np.eye(n)[j]*.6 for j in range(n)]),xatol=.05,fatol=.5)); x=o.x; A=s.kern(x,D,G); A[e]+=np.exp(2*x[6])+1e-10; r=np.exp(2*x[6])*cho_solve(cho_factor(A,lower=True),yi); sg=1.4826*np.median(np.abs(r-np.median(r))); i=i[np.abs(r)<5*sg]
        s.x=x; return s
    def solve(s,seg=1100,ov=110):
        n=len(s.t); ns=max(1,int(round(n/seg))); ed=np.linspace(0,n,ns+1).astype(int); s.seg=[]; s.z=np.full(n,np.nan); s.used=np.zeros(n,bool); x=s.x; nv=np.exp(2*x[6])+1e-10
        for lo,hi in zip(ed[:-1],ed[1:]):
            r=np.arange(max(0,lo-ov),min(n,hi+ov)); tr=r[s.train[r]]
            for it in range(3):
                A=s.kern(x,*s.parts(tr,tr)); A[np.diag_indices(len(tr))]+=nv; c=cho_factor(A,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,s.y[tr],check_finite=False); q=nv*a; sg=1.4826*np.median(np.abs(q-np.median(q)))
                if it<2: tr=tr[np.abs(q)<4.5*sg]
            Ki=cho_solve(c,np.eye(len(tr)),check_finite=False); te=np.setdiff1d(np.arange(lo,hi),tr); z=a/np.diag(Ki); k=(tr>=lo)&(tr<hi); s.z[tr[k]]=z[k]; s.used[tr[k]]=True
            if len(te): s.z[te]=s.y[te]-s.kern(x,*s.parts(te,tr))@a
            pos=np.full(n,-1); pos[tr]=np.arange(len(tr)); s.seg.append((lo,hi,Ki,a,pos))
        s.z*=s.sc; s.sig=1.4826*np.nanmedian(np.abs(s.z[s.used])); return s
    def real(s,P,T0,du,oth=None):
        q=tmpl((s.t-T0+P/2)%P-P/2,du); g=(q>0)&np.isfinite(s.z)&(s.z<4.5*s.sig)&(s.z>-9*s.sig)
        if oth is not None: g&=~oth
        return (q[g]*s.z[g]).sum(),(q[g]**2).sum(),q,g
    def fakes(s,P,T0,du,phs):
        out=[]
        for f in phs:
            q=tmpl((s.t-T0-f*P+P/2)%P-P/2,du); i=np.where((q>0)&s.used)[0]; a=b=0.
            if len(i): 
                cy=np.round((s.t[i]-T0-f*P)/P)
                for c in np.unique(cy):
                    j=i[cy==c]; m=j[len(j)//2]; lo,hi,Ki,al,pos=next(v for v in s.seg if v[0]<=m<v[1]); j=j[pos[j]>=0]
                    if not len(j): continue
                    p=pos[j]; z=np.linalg.solve(Ki[np.ix_(p,p)],al[p])*s.sc; g=(z<4.5*s.sig)&(z>-9*s.sig); a+=(q[j][g]*z[g]).sum(); b+=(q[j][g]**2).sum()
            out.append((a,b))
        return np.array(out)
def campaign(e,c,x,ephs,ntest,prot=None,nf=160,cent=True):
    """everything for one campaign: light curves, depth and centroid of the first ntest signals with fake-transit statistics"""
    b=K.get(K.u_tp(e,c)); d=phot.parse(b); a,dd=loc.sky(x,c); r=phot.lightcurve(d,a,dd,ret=True)
    if r is None: return None
    nbv=npld.neighbours_basis(e,c) if cent else None; g=r['good']&~r['thr']; M=None
    if nbv is not None:
        cad,X,fp=nbv; m={int(q):i for i,q in enumerate(cad)}; ix=np.array([m.get(int(q),-1) for q in d['cad']]); XN=np.where((ix>=0)[:,None],X[np.maximum(ix,0)],np.nan); gx=g&np.isfinite(XN).all(1)&(np.abs(np.nan_to_num(XN)).sum(1)>0)
        if gx.sum()>.7*g.sum(): g=gx; M=cen.motion(XN,g)
    im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); er=np.nanmedian(d['e'][g],0); sn=np.where(np.isfinite(er)&(er>0),r['s']/er,0); core=(rr<3.)&np.isfinite(im)&(sn>.06*np.nanmax(sn)); small=core&(rr<1.6); cc=(rr<2.05)&np.isfinite(im)&(r['s']>0); T=r['t'][g]; F=r['F'][g].reshape(g.sum(),ny,nx); F=np.where(np.isfinite(F),F,np.nanmedian(F,0)[None]); tot=F[:,core].sum(1); k=(tot>.4*np.median(tot))&(tot<2.5*np.median(tot)); T,F=T[k],F[k]; M=M[k] if M is not None else None; msk=np.zeros(len(T),bool)
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<.5*du+.5*EXP+.002
    L={}
    for nm,m in(('all',core),('small',small)):
        if m.sum()<2: continue
        y=F[:,m].sum(1); y=y/np.median(y)-1; L[nm]=S_(T,y,gppld.feats(F[:,m]),~msk,'f',prot).tune().solve()
    if M is not None and cc.sum()>=4:
        w=F[:,cc]; tt=w.sum(1)
        for nm,c0 in(('x',xx),('y',yy)): L[nm]=S_(T,(w*c0[cc]).sum(1)/tt,M,~msk,'c').tune().solve()
    rng=np.random.default_rng(3); out=dict(epic=e,camp=c,ephs=ephs,t=T,z={n:v.z.astype('f4') for n,v in L.items()},used={n:v.used for n,v in L.items()},sig={n:v.sig for n,v in L.items()},core=core,im=im,shape=im.shape,mask=dict(all=core,small=small),A=cenall.cd(d['h1']),thr=d['t'][np.isfinite(d['t'])&((d['q']&(1<<20))!=0)],tall=d['t'][np.isfinite(d['t'])&(d['t']>0)],res=[])
    for i in range(ntest):
        P,T0,du=ephs[i]; oth=np.zeros(len(T),bool)
        for j,(p,t0,d_) in enumerate(ephs):
            if j!=i: oth|=np.abs((T-t0+p/2)%p-p/2)<.5*d_+.5*EXP
        ph=rng.uniform(.03,.97,nf); R={};N={};ev=[]
        for nm,v in L.items(): a_,b_,q,gg=v.real(P,T0,du,oth); R[nm]=(a_,b_); N[nm]=v.fakes(P,T0,du,ph)
        v=L['all']; a_,b_,q,gg=v.real(P,T0,du,oth); cy=np.round((T-T0)/P).astype(int)
        for n_ in np.unique(cy[gg]): h=gg&(cy==n_); ev.append((int(n_),-(q[h]*v.z[h]).sum()/(q[h]**2).sum(),v.sig/np.sqrt((q[h]**2).sum()),int(h.sum())))
        s2=v.real(P,T0+P/2,du,oth); out['res'].append(dict(real=R,null=N,ev=ev,half=s2[:2]))
    return out
def joint(os_,i,camps):
    """depth (both apertures) and position from all campaigns, with errors from the fake transits"""
    X={}
    for nm in('all','small'):
        A=B=0;Nn=0;per=[]
        for o in os_:
            if o['camp'] not in camps or nm not in o['res'][i]['real']: continue
            a,b=o['res'][i]['real'][nm]; w=1/o['sig'][nm]**2; A+=w*a;B+=w*b;Nn=Nn+w*o['res'][i]['null'][nm]; per.append((o['camp'],-a/b if b>0 else np.nan,o['sig'][nm]/np.sqrt(b) if b>0 else np.nan))
        if B<=0: continue
        g=Nn[:,1]>.5*B; s=-Nn[g,0]/np.sqrt(Nn[g,1]); infl=max(1.,np.std(s)) if g.sum()>20 else 1.; X[nm]=dict(d=-A/B,e=infl/np.sqrt(B),S=-A/np.sqrt(B)/infl,infl=infl,fmax=float(s.max()/infl) if g.sum() else np.nan,per=[(c,d,e_*infl) for c,d,e_ in per])
    if 'all' not in X: return None
    d=X['all']['d']; Wt=np.zeros((2,2));v=np.zeros(2);Z=[]
    for o in os_:
        r=o['res'][i]
        if o['camp'] not in camps or 'x' not in r['real'] or r['real']['x'][1]<=0 or r['real']['y'][1]<=0: continue
        B_=-o['A']; s=B_@np.array([r['real'][q][0]/r['real'][q][1] for q in 'xy']); nx,ny=r['null']['x'],r['null']['y']; g=(nx[:,1]>.5*r['real']['x'][1])&(ny[:,1]>.5*r['real']['y'][1])
        if g.sum()<20: continue
        q=(B_@np.array([nx[g,0]/nx[g,1]*np.sqrt(nx[g,1]/r['real']['x'][1]),ny[g,0]/ny[g,1]*np.sqrt(ny[g,1]/r['real']['y'][1])])).T; m=1.4826*np.median(np.abs(q),0); u=np.clip(q,-6*m,6*m); C=np.cov(u.T)/d**2; I=np.linalg.inv(C); Wt+=I; v+=I@(s/d); Z.append((I,q/d))
    if len(Z):
        C=np.linalg.inv(Wt); p=C@v; chi=float(p@Wt@p); rng=np.random.default_rng(5); nul=[]
        for _ in range(3000): vv=sum(I@z[rng.integers(len(z))] for I,z in Z); q=C@vv; nul.append(q@Wt@q)
        X['pos']=dict(p=p,C=C,chi=chi,fa=float(np.mean(np.array(nul)>=chi)))
    ev=[(o['camp'],)+t for o in os_ if o['camp'] in camps for t in o['res'][i]['ev']]; X['ev']=ev; od=[0,0,0,0]
    for c,n,dd,ee,k in ev: j=0 if n%2 else 2; od[j]+=dd/ee**2;od[j+1]+=1/ee**2
    X['oe']=abs(od[0]/od[1]-od[2]/od[3])/np.sqrt(1/od[1]+1/od[3])/X['all']['infl'] if od[1]*od[3]>0 else np.nan; h=[(o['res'][i]['half'],o['sig']['all']) for o in os_ if o['camp'] in camps]; hb=sum(b/s**2 for (a,b),s in h); X['half']=-sum(a/s**2 for (a,b),s in h)/np.sqrt(hb)/X['all']['infl'] if hb>0 else np.nan; return X
