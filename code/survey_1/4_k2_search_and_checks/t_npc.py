import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import pix,npld,phot,numpy as np
from tpfvet import tmpl
for e in (228740289,249631677,210396566):
    x=pix.q[(pix.q.epic==e)&(pix.q.kind=='multi')].iloc[0]; c=int(x.camps); a,dd=pix.sky(e,c); r=npld.prepare(e,c,a,dd); t=r['t']; g=r['good']&~r['thr']&np.isfinite(r['X1N']).all(1)&(np.abs(r['X1N']).sum(1)>0); X=r['X1N'][g]; T=t[g]-t[g].min(); L=T.max()+1e-3; S=phot.bspl(T,int(np.ceil(L/0.8)),L); im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; core=(np.hypot(xx-r['cx'],yy-r['cy'])<3.2)&np.isfinite(im)&(r['s']>0); y=np.nansum(r['F'][g][:,core],1); y=y/np.median(y)-1; q=tmpl((t[g]-x['T0']+x['P']/2)%x['P']-x['P']/2,x['dur'])>0
    med=np.median(X,0); sd=np.std(X-med,0); nz=1.4826*np.median(np.abs(np.diff(X,axis=0)),0)/1.414; rs=[]
    for nm,Z in (('raw',X-med),('whitened',(X-med)/np.maximum(nz,1e-9))):
        Z=np.clip(Z,-50*1.4826*np.median(np.abs(Z),0)-1e-12,50*1.4826*np.median(np.abs(Z),0)+1e-12); U,s_,V=np.linalg.svd(Z-Z.mean(0),full_matrices=False)
        for k in (10,30,80,160):
            P=U[:,:k]*np.sqrt(len(U)); 
            for quad in (0,4):
                B=[P]+[np.clip(P[:,i]*P[:,j],-20,20)[:,None] for i in range(quad) for j in range(i,quad)]; B=np.concatenate(B,1); bl=((T)/2).astype(int)%5
                for lam in (1e-7,1e-5,1e-4,1e-3):
                    m0=~q&(np.abs(y)<0.2); res=np.zeros(len(T)); fit=m0.copy()
                    for it in range(2):
                        for f in range(5): m=fit&(bl!=f); p=npld.solve(S,B,y[:,None],m,lam); res[bl==f]=(y[:,None]-p)[bl==f,0]
                        s=1.4826*np.median(np.abs(res[m0]-np.median(res[m0]))); fit=m0&(np.abs(res)<4*s)
                    rs.append((round(s*1e6),nm,k,quad,lam))
    rs.sort(); print(e,'EV per-exposure noise',round(x.sig*1e6),'| best settings (cross-validated noise ppm):',rs[:6])
