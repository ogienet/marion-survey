import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import pix,phot,k2lc as K,numpy as np
from tpfvet import tmpl
def loess(T,X,Y,y,tr,want,K_,st,sx,quad=False):
    out=np.full(len(T),np.nan); W=int(3*st/0.0204); pos=np.searchsorted(tr,np.arange(len(T)))
    for i in want:
        c=tr[max(0,pos[i]-W):pos[i]+W]; c=c[c!=i]
        if len(c)<25: continue
        a=(T[c]-T[i])/st; b=(X[c]-X[i])/sx; d=(Y[c]-Y[i])/sx; q=a*a+b*b+d*d
        if len(c)>K_: k=np.argpartition(q,K_)[:K_]; c,a,b,d,q=c[k],a[k],b[k],d[k],q[k]
        w=(1-(q/q.max())**1.5)**2+1e-3; A=np.c_[np.ones(len(c)),a,b,d]
        if quad: A=np.c_[A,b*b,d*d,b*d]
        AW=A*w[:,None]; N=AW.T@A+np.diag([0]+[1e-3]*(A.shape[1]-1))*w.sum(); s=np.linalg.solve(N,AW.T@y[c]); out[i]=y[i]-s[0]
    return out
for e in (228740289,249631677,210396566,211414619):
    x=pix.q[(pix.q.epic==e)&(pix.q.kind=='multi')].iloc[0]; c=int(str(x.camps).split('/')[0]); a,dd=pix.sky(e,c); d=phot.parse(K.get(K.u_tp(e,c))); r=phot.lightcurve(d,a,dd,ret=True); g=r['good']&~r['thr']&np.isfinite(r['x']); im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); core=(rr<3.0)&np.isfinite(im)&(r['s']>0); c2=(rr<2.3)&np.isfinite(im); F=r['F'][g]; T=r['t'][g]; y=np.nansum(F[:,core],1); y=y/np.median(y); w=np.clip(np.nan_to_num(F[:,c2]),0,None); cx=(w*xx[c2]).sum(1)/w.sum(1); cy=(w*yy[c2]).sum(1)/w.sum(1); q=tmpl((T-x['T0']+x['P']/2)%x['P']-x['P']/2,x['dur'])>0
    ok=np.abs(y-np.median(y))<0.25; tr=np.where(~q&ok&(np.abs(cx-np.median(cx))<1.5)&(np.abs(cy-np.median(cy))<1.5))[0]; rng=np.random.default_rng(0); want=np.sort(rng.choice(tr,500,replace=False)); R=[]
    for nm,X,Y,sc in (('POS_CORR',r['x'][g],r['y'][g],(0.03,0.055)),('own centroid',cx,cy,(0.006,0.015,0.04))):
        for sx in sc:
            for st in (0.7,1.6):
                for K_ in (35,70):
                    for qd in (False,True): z=loess(T,X,Y,y,tr,want,K_,st,sx,qd); R.append((round(1.4826*np.nanmedian(np.abs(z-np.nanmedian(z)))*1e6),nm,sx,st,K_,qd))
    R.sort(); print(e,'EV',round(x.sig*1e6),'| best POS_CORR',[v for v in R if v[1][0]=='P'][0],'| best own',[v for v in R if v[1][0]=='o'][:4],flush=True)
