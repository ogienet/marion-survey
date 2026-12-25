# own photometry of the group stars from the target pixel files: two apertures (whole = 3 px radius, small = 1.6 px radius) and four half images,
# each decorrelated on its own with the Gaussian process; every listed signal of the star is masked while the model is trained and then measured.
import sys,os,time,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2t/code'); import phot,gppld,k2lc as K,loc
from tpfvet import pixmodel; from scipy.optimize import least_squares
W='/home/claude/marion/k2t/'; O=W+'out/vp/'; os.makedirs(O,exist_ok=True); EXP=0.0204335981
def own(e,c,x,ephs,neigh=(),regs=('all','small','left','right','low','high')):
    b=K.get(K.u_tp(e,c))
    if b is None: return None
    d=phot.parse(b); a,dd=loc.sky(x,c); r=phot.lightcurve(d,a,dd,ret=True)
    if r is None: return None
    g=r['good']&~r['thr']; im=r['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; rr=np.hypot(xx-r['cx'],yy-r['cy']); er=np.nanmedian(d['e'][g],0); sn=np.where(np.isfinite(er)&(er>0),r['s']/er,0); core=(rr<3.0)&np.isfinite(im)&(sn>0.06*np.nanmax(sn)); T=r['t'][g]; F=r['F'][g]; F=np.where(np.isfinite(F),F,np.nanmedian(F,0)[None]); tot=F[:,core].sum(1); k=(tot>0.4*np.median(tot))&(tot<2.5*np.median(tot)); F=F[k];T=T[k]
    msk=np.zeros(len(T),bool)
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<0.5*du+0.5*EXP+0.002
    bb=np.isfinite(im)&(rr<2.3); st=least_squares(lambda p:((pixmodel(p,yy,xx)-im)[bb]/np.sqrt(np.abs(im[bb])+0.02*np.nanmax(im[bb])+1)),[np.nansum(im[bb]),r['cx'],r['cy'],0.6],bounds=([0,r['cx']-1.5,r['cy']-1.5,0.3],[np.inf,r['cx']+1.5,r['cy']+1.5,1.6])).x
    M=dict(all=core,small=core&(rr<1.6),left=core&(xx<=st[1]),right=core&(xx>st[1]),low=core&(yy<=st[2]),high=core&(yy>st[2]))
    out=dict(epic=e,camp=c,star=st,im=im,core=core,t=T,ephs=ephs,z={},used={},mask=M,light={},shape=im.shape); x0=None
    for nm in regs:
        m=M[nm]
        if m.sum()<2: continue
        G=gppld.GP(T,F[:,m],~msk); G.tune(nsub=750 if nm=='all' else 600,x0=x0,maxfev=130 if nm=='all' else 80); out['z'][nm]=G.detrend().astype('f4'); out['used'][nm]=G.used.copy(); out['light'][nm]=float(np.nansum(im[m])); x0=G.x if nm=='all' else x0
    ox,oy=st[1]-r['px'],st[2]-r['py']; out['neigh']=[(n[2],(px+ox-st[1])*3.98,(py+oy-st[2])*3.98) for n in neigh for px,py in [phot.sky2pix(d['h1'],n[0],n[1])]]; out['wcs']=(ox*3.98,oy*3.98)
    return out
def meas(o,k):
    """depth, error, noise, single events of signal k in every region"""
    P,T0,du=o['ephs'][k]; R={}; oth=np.zeros(len(o['t']),bool)
    for j,(p,t0,d_) in enumerate(o['ephs']):
        if j!=k: oth|=(np.abs((o['t']-t0+p/2)%p-p/2)<0.5*d_+0.5*EXP)
    oth&=~(np.abs((o['t']-T0+P/2)%P-P/2)<0.5*du+0.5*EXP) if oth.mean()<0.3 else oth
    for nm,z in o['z'].items():
        z=np.where(oth,np.nan,z); v=loc.measure(o['t'],z,o['used'][nm]&~oth,[(P,T0,du)]); R[nm]=None if v is None else dict(depth=v[0],e=v[1],noise=v[2],ev=v[3])
    return R
def where(o,R):
    """best source position (arcsec, detector x and y from the star) from the depths of the half images; chi2 of the star's own position; chi2 of each neighbour"""
    im=o['im']; ny,nx=im.shape; yy,xx=np.mgrid[0:ny,0:nx]; st=o['star']; M=o['mask']; core=M['all']
    if any(R.get(n) is None for n in('left','right','low','high')): return None
    def frac(X,Y,m): return pixmodel([1,X,Y,st[3]],yy,xx)[m].sum()
    sA=frac(st[1],st[2],core); base={n:frac(st[1],st[2],M[n])/sA for n in M}
    pr=[('left','right'),('low','high')]
    def chi(X,Y):
        fA=max(frac(X,Y,core),1e-4); c_=0
        for a_,b_ in pr:
            ma=frac(X,Y,M[a_])/fA/base[a_]; mb=frac(X,Y,M[b_])/fA/base[b_]; u=R[a_]['depth']*mb-R[b_]['depth']*ma; s=np.hypot(R[a_]['e']*mb,R[b_]['e']*ma); c_+=(u/s)**2
        return c_
    gx=np.linspace(-3,3,49); C=np.array([[chi(st[1]+u,st[2]+v) for u in gx] for v in gx]); L=np.exp(-0.5*(C-C.min())); ux=(L.sum(0)*gx).sum()/L.sum(); uy=(L.sum(1)*gx).sum()/L.sum(); sx=np.sqrt((L.sum(0)*(gx-ux)**2).sum()/L.sum()); sy=np.sqrt((L.sum(1)*(gx-uy)**2).sum()/L.sum())
    return dict(chi_star=float(chi(st[1],st[2])),chi_min=float(C.min()),dx=ux*3.98,ex=sx*3.98,dy=uy*3.98,ey=sy*3.98,neigh=[(n[0],n[1],n[2],float(chi(st[1]+n[1]/3.98,st[2]+n[2]/3.98))) for n in o['neigh']])
def line(o,k):
    R=meas(o,k); a=R['all']; P=o['ephs'][k][0]
    if a is None: return f"{o['epic']} C{o['camp']} P {P:.4f}: no data in transit"
    s=f"{o['epic']} C{o['camp']} P {P:.4f} | "+' '.join(f"{n} {R[n]['depth']*1e6:.0f}+-{R[n]['e']*1e6:.0f} ({R[n]['depth']/R[n]['e']:.1f})" for n in('all','small') if R.get(n))+f" | noise {a['noise']*1e6:.0f} ppm"
    w=where(o,R)
    if w: s+=' | '+' '.join(f"{n} {R[n]['depth']*1e6:.0f}+-{R[n]['e']*1e6:.0f}" for n in('left','right','low','high'))+f" | source {w['dx']:+.1f}+-{w['ex']:.1f} {w['dy']:+.1f}+-{w['ey']:.1f} arcsec, chi2 star {w['chi_star']:.1f}"+''.join(f" nb[{n[0]:.1f} at {np.hypot(n[1],n[2]):.0f}\"] {n[3]:.0f}" for n in w['neigh'])
    return s
if __name__=='__main__':
    S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); Q=pd.read_pickle(W+'out/grp_sig.pkl'); L=[l.split() for l in open(W+'data/groups.txt') if l.strip()]; grp=sys.argv[1]; regs=('all','small','left','right','low','high') if len(sys.argv)<3 else tuple(sys.argv[2].split(','))
    stars=[int(v) for v in grp.split(',')] if grp[0].isdigit() else list(dict.fromkeys(int(l[1]) for l in L if l[0]==grp)); print(grp,len(stars),'stars',flush=True)
    for e in stars:
        q=Q[(Q.epic==e)&(Q.kind=='multi')&(Q.alone!=1)]; ephs=[]; camps=set()
        for l in L:
            if int(l[1])!=e: continue
            P=float(l[2]); z=q[np.abs(q.P/P-1)<2e-3].sort_values('S',ascending=False)
            if len(z)==0: z=Q[(Q.epic==e)&(np.abs(Q.P/P-1)<2e-3)].sort_values('S',ascending=False)
            if len(z)==0: print(e,P,'not found again in the rerun',flush=True); continue
            z=z.iloc[0]; ephs.append((z.P,z.T0,z.dur)); camps|=set(int(c) for c in str(z.camps).split('/'))
        nb=pd.read_csv(W+f'out/nb/{e}.csv') if os.path.exists(W+f'out/nb/{e}.csv') else None; ng=[]
        if nb is not None and len(nb):
            c1=[c for c in nb.columns if c.lower() in('ra','dec','phot_g_mean_mag','g')]; 
        for c in sorted(camps):
            f=O+f'{e}_{c}.pkl'; t0=time.time()
            if os.path.exists(f): o=pickle.load(open(f,'rb'))
            else:
                try: o=own(e,c,S.loc[e],ephs,ng,regs)
                except Exception as z: print(e,c,type(z).__name__,z,flush=True); continue
                if o is None: print(e,c,'no star in the stamp',flush=True); continue
                pickle.dump(o,open(f,'wb'))
            for k in range(len(o['ephs'])): print(line(o,k)+(f" | {time.time()-t0:.0f} s" if k==0 else ''),flush=True)
    print('VPDONE',grp,flush=True)
