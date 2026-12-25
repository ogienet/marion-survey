# contact sheets for eye inspection: one row per candidate
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,srun
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
W='/home/claude/marion/k2/data/'
def binned(ph,r,w,edges):
    i=np.digitize(ph,edges)-1; n=len(edges)-1; g=(i>=0)&(i<n); a=np.bincount(i[g],(r*w)[g],n); b=np.bincount(i[g],w[g],n); return 0.5*(edges[1:]+edges[:-1]),np.where(b>0,a/np.maximum(b,1e-30),np.nan),1/np.sqrt(np.maximum(b,1e-30))
def row(ax,A,B,x,title,others=()):
    P,T0,du=x['P'],x['T0'],x['dur']; a=ax
    for k,(S,nm) in enumerate(((A,'main'),(B,'second'))):
        if S is None: a[k].axis('off'); continue
        t=S.t+S.tref; ph=((t-T0+P/2)%P-P/2)*24; lim=max(4.0,4*du*24); lim=min(lim,P*12); g=np.abs(ph)<lim; a[k].plot(ph[g],S.r[g]*1e3,'.',ms=1.5,color='0.7'); bw=max(0.25,du*24/4); e=np.arange(-lim,lim+bw,bw); c,y,ey=binned(ph,S.r,S.w,e); a[k].errorbar(c,y*1e3,ey*1e3,fmt='o',ms=3,color='C0' if k==0 else 'C1',lw=.8); s=np.nanstd(S.r[g])*1e3; a[k].set_ylim(-4*s if s*4>2.2*abs(x['depth'])*1e3 else -2.5*abs(x['depth'])*1e3,3*s); a[k].axhline(0,color='k',lw=.4); st=S.stats(P,T0-S.tref,du); a[k].set_title((title+' ' if k==0 else '')+f"{nm} S/N {st['S']:.1f} n{st['ntr']}" if st else title,fontsize=6.5,loc='left')
    c,N,D,k=A.events(P,T0-A.tref,du); g=D>0.2*np.quantile(D,.8); rn=A.rn(du); a[2].errorbar(c[g],-N[g]/D[g]*1e3,rn/np.sqrt(D[g])*1e3,fmt='o',ms=2.5,lw=.7,color='C0'); a[2].axhline(0,color='k',lw=.4); a[2].axhline(x['depth']*1e3,color='C3',lw=.6); a[2].set_title(f"P={P:.5f} d  dur {du*24:.2f} h  depth {x['depth']*1e6:.0f} ppm",fontsize=6.5,loc='left')
    if B is not None:
        c,N,D,k=B.events(P,T0-B.tref,du); g=D>0.2*np.quantile(D,.8); a[2].errorbar(c[g]+0.15,-N[g]/D[g]*1e3,B.rn(du)/np.sqrt(D[g])*1e3,fmt='s',ms=2,lw=.5,color='C1')
    t=A.t+A.tref; ph=((t-T0)/P+0.25)%1-0.25; e=np.linspace(-.25,.75,int(np.clip(P/max(du,0.03),20,120))+1); c,y,ey=binned(ph,A.r,A.w,e); a[3].errorbar(c,y*1e6,ey*1e6,fmt='.',ms=3,lw=.6,color='C0'); a[3].axhline(0,color='k',lw=.4); a[3].set_title(f"all phases; odd-even {x.get('oe',np.nan):.1f} sig, phase .5 S/N {x.get('S2',np.nan):.1f}",fontsize=6.5,loc='left')
    a[4].plot(t,A.r*1e3,',',color='0.5'); n0=int(np.ceil((t.min()-T0)/P)); q=T0+P*np.arange(n0,n0+int((t.max()-t.min())/P)+1); a[4].plot(q,np.full(len(q),np.nanpercentile(A.r,0.3)*1e3),'^',ms=3,color='C3'); a[4].set_title(f"chi2 {x['chi']:.2f}  w/o best {x['S1']:.1f}  noise {A.rv[2]:.2f}/{A.rv[6]:.2f}",fontsize=6.5,loc='left')
    for z in a: z.tick_params(labelsize=5.5,length=2)
def sheets(rows,getter,out,per=7):
    fs=[]
    for i in range(0,len(rows),per):
        q=rows[i:i+per]; f,ax=plt.subplots(len(q),5,figsize=(17,2.05*len(q)),gridspec_kw=dict(width_ratios=[1.1,1.1,1.2,1.2,1.5]),squeeze=False)
        for j,x in enumerate(q):
            A,B=getter(x); row(ax[j],A,B,x,x.get('label',str(x['epic'])))
        f.tight_layout(pad=.4,h_pad=.5,w_pad=.4); n=f'{out}_{i//per:03d}.png'; f.savefig(n,dpi=105); plt.close(f); fs.append(n)
    return fs
