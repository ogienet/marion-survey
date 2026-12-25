from place import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from see import flat
def lossmap(i,x,dur,c,curve='ROLL'):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e); o=load(l.e,c); roll(o); q=R[c][curve]; good=q.good.copy(); w=np.abs(q.t-x)<dur; good|=w&(np.abs(flat(q))<10*q.sg)
    idx,Y,Rr,Q=pixres(o,q,good); t=q.t[good]; s1=1.4826*np.median(np.abs(Rr),0)+1e-9; med=np.median([np.vstack([Rr[:1],Rr[:-1]]),np.vstack([Rr[1:],Rr[-1:]]),np.vstack([Rr[2:],Rr[-2:]])],0); bad=np.abs(Rr-med)>7*s1; Rr=np.where(bad,med,Rr)
    tt=np.arange(t[0]+0.2,t[-1]-0.2,max(dur/2,0.04)); tt=tt[~near(tt,D,dur/2+0.05)]; N,Dn=sums(t,Rr,Q,dur,np.r_[x,tt]); I=-N[0]/Dn[0]; k=Dn[1:]>0.5*full(dur); NU=(-N[1:][k]/np.sqrt(Dn[1:][k])[:,None])/np.sqrt(Dn[0]); return o,I.reshape(o.img.shape),NU.std(0).reshape(o.img.shape),t,Rr.reshape(-1,*o.img.shape)
P=[(1005,2312.92,0.30,5),(1005,3337.85,0.40,16),(1003,2312.99,0.39,5),(1007,3449.40,0.23,18)]
fig,ax=plt.subplots(2,4,figsize=(19,9.5))
for a,(i,x,d,c) in zip(ax.T,P):
    o,I,sd,t,_=lossmap(i,x,d,c); v=np.nanpercentile(np.abs(I[o.val]),98); a[0].imshow(np.where(o.val,I,np.nan),origin='lower',cmap='RdBu_r',vmin=-v,vmax=v); a[0].contour(np.log10(np.clip(o.im0,1,None)),levels=[2.5,3.5,4.,4.5],colors='k',linewidths=.6); a[0].set_title(f'{i} C{c} {x:.2f} lost e/s, scale {v:.0f}'); z=I/(sd+1e-9); a[1].imshow(np.where(o.val,z,np.nan),origin='lower',cmap='RdBu_r',vmin=-6,vmax=6); a[1].set_title('lost / noise')
    j=np.argsort(-np.abs(np.where(o.val,z,0)).ravel())[:6]; nx=o.img.shape[1]; print(i,c,x,'total',f'{I[o.val].sum():.0f} e/s;',' '.join(f'({p%nx},{p//nx}) lost {I.ravel()[p]:.0f}+-{sd.ravel()[p]:.0f} light {o.im0.ravel()[p]:.0f}' for p in j))
plt.tight_layout(); plt.savefig(B+'plots/map5.png',dpi=48)
