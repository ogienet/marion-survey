"""sudden drop: which pixels lose light between the exposures just before and just after?  straight lines (against time and pointing) through n exposures on each side, difference at the moment of the drop"""
from curves import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def go(e,c,x,n=9,ax=None,lab=''):
    o=load(e,c); roll(o); idx=np.where(o.g0)[0]; t=o.t[idx]; k0=np.searchsorted(t,x); F=np.nan_to_num(o.g[idx]).reshape(len(idx),-1)
    def step(k):
        i=np.arange(k-n,k+n)
        if i[0]<0 or i[-1]>=len(t) or t[i[-1]]-t[i[0]]>2.6*n*CAD or (o.thr[idx[i[0]]:idx[i[-1]]+1]).any(): return None
        tt=t[i]-0.5*(t[k-1]+t[k]); A=np.c_[np.ones(2*n),tt,tt*(tt>0),(tt>0)]; return np.linalg.lstsq(A,F[i],rcond=None)[0][3]
    S=step(k0); nul=[step(k) for k in range(n,len(t)-n,3) if abs(t[k]-x)>0.4]; nul=np.array([v for v in nul if v is not None]); val=o.val.ravel(); sd=1.4826*np.median(np.abs(nul-np.median(nul,0)),0); tot=S[val].sum(); st=nul[:,val].sum(1); s1=1.4826*np.median(np.abs(st-np.median(st)))
    im=o.im0.ravel(); u=val&(im>0.004*im.max()); J=-S; order=np.argsort(-J*val)[:5]; ny,nx=o.img.shape
    # star-shaped?  best multiple of the star's image, and what is left
    W=1/np.sqrt(sd[u]**2+np.median(sd[u])**2*0.05); a=((J[u]*W)@(im[u]*W))/((im[u]*W)@(im[u]*W)); chi=(((J[u]-a*im[u])*W)**2).sum(); cn=[]
    for v in nul: v=-v[u]; b=((v*W)@(im[u]*W))/((im[u]*W)@(im[u]*W)); cn.append((((v-b*im[u])*W)**2).sum())
    top=J*val; share=np.sort(top)[::-1][:1].sum()/max(-tot,1e-9)
    print(f"{lab} {e} C{c} jump at {0.5*(t[k0-1]+t[k0]):.3f}: total {tot:.0f} e/s = {tot/im[val].sum()*1e6:.0f} ppm ({tot/s1:.1f}s); left after a star-shaped loss: chi2 {chi:.0f} for {u.sum()} px, usual {np.median(cn):.0f}, as large in {(np.array(cn)>=chi).mean():.3f} of other times; strongest pixels: "+' '.join(f"({p%nx},{p//nx}) lost {J[p]:.0f}+-{sd[p]:.0f} (star-shaped {-tot*im[p]/im[val].sum():.0f})" for p in order)+f"; share of the strongest pixel {share:.2f}",flush=True)
    if ax is not None:
        w=np.abs(t-x)<0.9
        for r,p in enumerate(order[:4]): y=F[w,p]; ax[0].plot((t[w]-x)*24,(y-np.median(y))/np.std(y)-5*r,'.-',lw=.5,ms=4); ax[0].text(-21,-5*r+1.5,f'px ({p%nx},{p//nx}) {im[p]:.0f} e/s',fontsize=8)
        ax[0].axvline(0,c='k',lw=.6); ax[0].set_title(f'{lab} {e} C{c}: pixels with the largest jump'); v=np.max(np.abs(J)); ax[1].imshow(np.where(o.val,J.reshape(ny,nx),np.nan),origin='lower',cmap='RdBu_r',vmin=-v,vmax=v); ax[1].contour(np.log10(np.clip(o.im0,1,None)),levels=[2.5,3.5,4.5],colors='k',linewidths=.6); ax[1].set_title('light lost in the jump')
if __name__=='__main__':
    fig,ax=plt.subplots(2,3,figsize=(17,10))
    # find the moment of the largest drop of the sum near the listed dips
    J=[(1005,211880704,5,2312.80),(1007,212087708,18,3449.26),(1005,211880704,16,3337.65)]
    for a,(i,e,c,x) in zip(ax.T,J):
        o=load(e,c); roll(o); idx=np.where(o.g0)[0]; t=o.t[idx]; f=np.nansum(np.where(o.val,o.g[idx],0),(1,2)); best=None
        for k in np.where(np.abs(t-x)<0.12)[0]:
            i0=np.arange(k-6,k+6); tt=t[i0]-0.5*(t[k-1]+t[k]); A=np.c_[np.ones(12),tt,tt*(tt>0),(tt>0)]; s=np.linalg.lstsq(A,f[i0],rcond=None)[0][3]
            if best is None or s<best[0]: best=(s,0.5*(t[k-1]+t[k]))
        go(e,c,best[1],ax=a,lab=str(i))
    plt.tight_layout(); plt.savefig(B+'plots/jump.png',dpi=52)
