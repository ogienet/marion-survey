# independent check of a K2 signal from the raw pixels, and where on the sky the dimming comes from.
# the light of the star is split into left/right and lower/upper halves; each half is decorrelated on its own with the Gaussian process.
# dimming on the star itself gives the same fractional depth in all of them; dimming on a neighbour does not.
import sys,os,time,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import phot,gppld,k2lc as K,post
from tpfvet import tmpl,pixmodel; from scipy.optimize import least_squares
EXP=0.0204335981; CAMPEP={0:2014.3,1:2014.5,2:2014.7,3:2014.95,4:2015.2,5:2015.4,6:2015.6,7:2015.85,8:2016.1,102:2016.6,111:2016.8,112:2016.85,12:2017.1,13:2017.3,14:2017.5,15:2017.75,16:2018.05,17:2018.25,18:2018.45,19:2018.7}
def sky(x,c): dt=CAMPEP[int(c)]-x.ref_epoch; return x.ra+np.nan_to_num(x.pmra)*dt/3.6e6/np.cos(np.radians(x.dec)),x.dec+np.nan_to_num(x.pmdec)*dt/3.6e6
def measure(T,z,used,ephs):
    P,T0,du=ephs[0]; q=tmpl((T-T0+P/2)%P-P/2,du); s=1.4826*np.nanmedian(np.abs(z[used])); fin=np.isfinite(z); w=(q>0)&fin&(z>-9*s)&(z<4.5*s); 
    if w.sum()<3: return None
    d=-(q[w]*z[w]).sum()/(q[w]**2).sum(); nl=[]
    for f in np.linspace(.04,.96,90): q2=tmpl((T-T0-f*P+P/2)%P-P/2,du); w2=(q2>0)&used; nl.append(-(q2[w2]*z[w2]).sum()/(q2[w2]**2).sum()) if (q2[w2]**2).sum()>0.35*(q[w]**2).sum() else None
    nl=np.array(nl); e=max(1.4826*np.median(np.abs(nl-np.median(nl))) if len(nl)>10 else 0, s/np.sqrt((q[w]**2).sum())); cyc=np.round((T-T0)/P).astype(int); ev=[(int(c),-(q[w&(cyc==c)]*z[w&(cyc==c)]).sum()/(q[w&(cyc==c)]**2).sum(),s/np.sqrt((q[w&(cyc==c)]**2).sum())) for c in np.unique(cyc[w])]; return d,e,s,ev
def check(e,c,x,ephs,neigh=(),halves=True,verbose=True):
    b=K.get(K.u_tp(e,c))
    if b is None: return None
    d=phot.parse(b); a,dd=sky(x,c); r=phot.lightcurve(d,a,dd,ret=True)
    if r is None: return None
    g=r['good']&~r['thr']; im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); er=np.nanmedian(d['e'][g],0); sn=np.where(np.isfinite(er)&(er>0),r['s']/er,0); core=(rr<3.0)&np.isfinite(im)&(sn>0.06*np.nanmax(sn)); T=r['t'][g]; F=r['F'][g]; F=np.where(np.isfinite(F),F,np.nanmedian(F,0)[None]); tot=F[:,core].sum(1); k=(tot>0.4*np.median(tot))&(tot<2.5*np.median(tot)); F=F[k];T=T[k]
    msk=np.zeros(len(T),bool)
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<0.5*du+0.5*EXP+0.002
    bb=np.isfinite(im)&(rr<2.3); st=least_squares(lambda p:((pixmodel(p,yy,xx)-im)[bb]/np.sqrt(np.abs(im[bb])+0.02*np.nanmax(im[bb])+1)),[np.nansum(im[bb]),r['cx'],r['cy'],0.6],bounds=([0,r['cx']-1.5,r['cy']-1.5,0.3],[np.inf,r['cx']+1.5,r['cy']+1.5,1.6])).x
    reg={'all':core}
    if halves: reg.update(left=core&(xx<=st[1]),right=core&(xx>st[1]),low=core&(yy<=st[2]),high=core&(yy>st[2]))
    out=dict(epic=e,camp=c,npix=int(core.sum()),star=st,im=im,reg={}); x0=None
    for nm,m in reg.items():
        if m.sum()<2: continue
        G=gppld.GP(T,F[:,m],~msk); G.tune(nsub=750 if nm=='all' else 600,x0=x0,maxfev=130 if nm=='all' else 80); z=G.detrend(); x0=G.x if nm=='all' else x0; v=measure(T,z,G.used,ephs)
        if v is None: continue
        out['reg'][nm]=dict(depth=v[0],e=v[1],noise=v[2],ev=v[3],light=float(np.nansum(im[m])),mask=m); 
        if nm=='all': out['t']=T; out['z']=z; out['used']=G.used
    # position: expected relative depth of each half for a source at (X,Y), from a Gaussian star image of the fitted width
    R=out['reg']
    if halves and len(R)==5:
        def frac(X,Y,m): return pixmodel([1,X,Y,st[3]],yy,xx)[m].sum()
        sA=frac(st[1],st[2],core); base={n:frac(st[1],st[2],reg[n])/sA for n in reg}
        def chi(X,Y):
            fA=max(frac(X,Y,core),1e-4); c_=0; 
            for a_,b_ in(('left','right'),('low','high')):
                ma=frac(X,Y,reg[a_])/fA/base[a_]; mb=frac(X,Y,reg[b_])/fA/base[b_]; u=R[a_]['depth']*mb-R[b_]['depth']*ma; s=np.hypot(R[a_]['e']*mb,R[b_]['e']*ma); c_+=(u/s)**2
            return c_
        gx=np.linspace(-2.5,2.5,51); C=np.array([[chi(st[1]+u,st[2]+v) for u in gx] for v in gx]); j=np.unravel_index(C.argmin(),C.shape); L=np.exp(-0.5*(C-C.min())); ux=(L.sum(0)*gx).sum()/L.sum(); uy=(L.sum(1)*gx).sum()/L.sum(); sx=np.sqrt((L.sum(0)*(gx-ux)**2).sum()/L.sum()); sy=np.sqrt((L.sum(1)*(gx-uy)**2).sum()/L.sum()); out.update(chi_star=chi(st[1],st[2]),chi_min=C.min(),off=((ux*3.98,sx*3.98),(uy*3.98,sy*3.98)),chimap=C)
        ox,oy=st[1]-r['px'],st[2]-r['py']; out['neigh']=[(n[2],(px+ox-st[1])*3.98,(py+oy-st[2])*3.98,chi(px+ox,py+oy)) for n in neigh for px,py in [phot.sky2pix(d['h1'],n[0],n[1])]]; out['wcs']=(ox*3.98,oy*3.98)
    if verbose: print(text(out),flush=True)
    return out
def text(o):
    R=o['reg']; a=R['all']; s=f"{o['epic']} C{o['camp']} own light curve: depth {a['depth']*1e6:.0f}+-{a['e']*1e6:.0f} ppm = {a['depth']/a['e']:.1f} sigma, noise {a['noise']*1e6:.0f} ppm, {o['npix']} px"
    if 'chi_star' in o: s+=' | halves '+' '.join(f"{n} {R[n]['depth']*1e6:.0f}+-{R[n]['e']*1e6:.0f}" for n in('left','right','low','high'))+f" | source offset {o['off'][0][0]:+.1f}+-{o['off'][0][1]:.1f}, {o['off'][1][0]:+.1f}+-{o['off'][1][1]:.1f} arcsec; chi2 on star {o['chi_star']:.1f}"
    return s
if __name__=='__main__':
    s=pd.read_parquet(post.W+'sample_k2.parquet').set_index('epic'); I,q=post.load('real'); os.makedirs(post.O+'loc',exist_ok=True)
    for a in sys.argv[1:]:
        e=int(a.split(':')[0]); it=int(a.split(':')[1]) if ':' in a else None; x=q[q.epic==e].sort_values('it'); y=(x[x.it==it] if it is not None else x[x.kind=='multi']).iloc[0]; ephs=[(y.P,y.T0,y.dur)]+[(p.P,p.T0,p.dur) for p in x[(x.it!=y.it)&(x.S>7)&(x.kind=='multi')].itertuples()]
        for c in str(y.camps).split('/'):
            f=post.O+f'loc/{e}_{c}_{y.P:.3f}.pkl'
            if os.path.exists(f): print(text(pickle.load(open(f,'rb')))); continue
            o=check(e,int(c),s.loc[e],ephs)
            if o is not None: pickle.dump(o,open(f,'wb'))
