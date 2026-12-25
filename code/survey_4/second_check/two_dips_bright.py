"""stars with overflow: loss image of each dip and the loss in regions (overflow columns, wings left / right, every catalogue neighbour), errors from other times"""
from place import *
from pics import nbrs
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def go(i,extra=()):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)+[(x,l.dur,0) for x in extra]; P=[]
    for x in list(l.tt)+list(extra):
        c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['ROLL']; good=q.good.copy()
        if good.mean()<0.9: good=R[c]['PLD'].good.copy()
        idx,Y,Rr,Q=pixres(o,q,good); t=q.t[good]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; im=o.im0; mx=np.nanmax(np.where(np.isfinite(o.f[o.ok]),o.f[o.ok],0),0); cols=np.where((mx>1.1e5).any(0))[0]
        tt=np.arange(t[0]+0.2,t[-1]-0.2,max(l.dur/2,0.04)); tt=tt[~near(tt,D,l.dur/2+0.05)]; N,Dn=sums(t,Rr,Q,l.dur,np.r_[x,tt]); I=-N[0]/Dn[0]; ok=Dn[1:]>0.5*full(l.dur); NU=(-N[1:][ok]/np.sqrt(Dn[1:][ok])[:,None])/np.sqrt(Dn[0])
        px,nb=nbrs(l.e,c,o); reg={'all':o.val,'full columns':o.val&np.isin(xx,cols),'left':o.val&(xx<cols.min()),'right':o.val&(xx>cols.max())}
        for n in nb:
            if -0.5<n[1]<nx-0.5 and -0.5<n[2]<ny-0.5: reg[f'{n[0]} Kp{n[3]:.1f} ({n[1]-px[0]:+.1f},{n[2]-px[1]:+.1f})']=o.val&(np.abs(xx-n[1])<1.5)&(np.abs(yy-n[2])<1.5)
        s=f'{i} {l.e} C{c} {x:.2f}:'; tot=I[reg['all'].ravel()].sum()
        for k,m in reg.items():
            u=m.ravel(); v=NU[:,u].sum(1); v=v[np.abs(v-np.median(v))<5*1.4826*np.median(np.abs(v-np.median(v)))]; s+=f" [{k}: lost {I[u].sum():.0f}+-{np.std(v):.0f} e/s of {im[m].sum():.3g} = {I[u].sum()/im[m].sum()*1e6:.0f}+-{np.std(v)/im[m].sum()*1e6:.0f} ppm"+(f"; if it were this one: {tot*0.7:.0f}" if 'Kp' in k else '')+"]"
        print(s,flush=True); P.append((c,x,I.reshape(ny,nx),NU.std(0).reshape(ny,nx),im,o.val,px,nb))
    fig,ax=plt.subplots(2,len(P),figsize=(5*len(P),9),squeeze=False)
    for a,(c,x,I,sd,im,val,px,nb) in zip(ax.T,P):
        v=np.nanpercentile(np.abs(np.where(val,I,np.nan)),97); a[0].imshow(np.where(val,I,np.nan),origin='lower',cmap='RdBu_r',vmin=-v,vmax=v); a[0].contour(np.log10(np.clip(im,1,None)),levels=[2.5,3.5,4.5,5],colors='k',linewidths=.6); a[0].plot(*px,'k*',ms=10); a[0].set_title(f'{i} C{c} {x:.2f} loss (red) +-{v:.0f}')
        a[1].imshow(np.where(val,I/(sd+np.median(sd[val])*.2),np.nan),origin='lower',cmap='RdBu_r',vmin=-6,vmax=6); a[1].set_title('loss / noise'); a[1].plot(*px,'k*',ms=10)
        for n in nb:
            for b in a: b.plot(n[1],n[2],'gx')
        for b in a: b.set_xlim(-.5,im.shape[1]-.5); b.set_ylim(-.5,im.shape[0]-.5)
    plt.tight_layout(); plt.savefig(f'{B}plots/loss_{i}.png',dpi=50); plt.close()
if __name__=='__main__':
    for a in sys.argv[1:]:
        try: go(int(a))
        except Exception:
            import traceback; traceback.print_exc()
