"""Place of the lost light, linear and nearly free of a PSF model.
loss image I = a*S + b*dS/dx + c*dS/dy  (S = the star's own mean image DURING the dips, neighbours' model light and sky removed; derivatives from the fitted PSF)
offset = -(b,c)/a  in pixels -> arcsec E,N.  Pixel noise covariance from ~500 other clocks (claimed dips and the other line of the star cut out).
Calibration: the same dip planted ON the star at the other clocks and measured in the same way -> error of the offset and p-value.
Second estimate, no covariance and no derivative: plain light centroid of the loss image against that of S in the same pixels."""
import run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
import pickle
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def go(e,nos=None,nn=500,rad=3.3,keep=True):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ex=EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]
    for q in own:
        q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*ch[str(q.c)]['cen']); w=q.o.wcs.wcs; q.M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600
    for i,r in enumerate(rows):
        if nos and r.no not in nos: continue
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]+ex; L=lcset(own,dur,oth) if oth else lcset(own,dur); so=nullscan(L,P,T0,dur); Tb=T0+so['claimr'][2]; dep=so['claimr'][0]
        rng=np.random.default_rng(8); cl=[]
        while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
        H=np.zeros((2,2)); hv=np.zeros(2); FH=[]; out=dict(no=int(r.no),e=e,per=[]); Num=0; txt=[]; cenl=[]
        for q,l in zip(own,L):
            o=q.o; f,shp=lossfun(q,l,dur); k,tk=events(P,Tb,l.tc[0],l.tc[-1]); I=f(tk); NU=[]
            for P1,T1 in cl:
                k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+.03]
                NU.append(f(t1)*np.sqrt(len(t1)/max(len(tk),1)) if len(t1)>=max(1,0.5*len(tk)) else np.full(len(I),np.nan))
            NU=np.array(NU); NU=NU[np.isfinite(NU).all(1)]
            wt=np.zeros(len(l.t))
            for a in tk: wt+=tmpl(l.t,a,dur)
            if wt.sum()<=0: continue
            idx=np.where(q.g)[0][l.good]; m=wt>0; S=np.nansum(o.g[idx[m]]*wt[m][:,None,None],0)/wt[m].sum(); S=np.where(o.val,S,0)
            ps=q.sc['psf']; x0,y0=q.sc['x0'],q.sc['y0']; G=q.G; Fg=q.sc['Fg']; F0=q.sc['co'][0]; yy,xx=np.mgrid[0:shp[0],0:shp[1]]
            # neighbours: model light taken off (free amplitudes where the scene has them)
            nb=np.zeros(shp); fr=q.sc['free']
            for j in range(1,len(G)):
                X=G.px[j]+q.sc['shift'][0]; Y=G.py[j]+q.sc['shift'][1]
                if not(-3<X<shp[1]+3 and -3<Y<shp[0]+3) or np.hypot(X-x0,Y-y0)<0.9 : continue
                amp=q.sc['co'][fr.index(j)] if j in fr else Fg[j]*F0
                if amp>0.003*F0: nb+=max(amp,0)*ps(X,Y)
            sky=q.sc['co'][-1]; S0=S-nb-sky; rr=np.hypot(xx-x0,yy-y0); S0=np.where(rr<4.2,S0,0)
            d=0.3; tot=ps(x0,y0).sum(); amp=(S0*ps(x0,y0)).sum()/(ps(x0,y0)**2).sum(); dx=amp*(ps(x0+d,y0)-ps(x0-d,y0))/(2*d); dy=amp*(ps(x0,y0+d)-ps(x0,y0-d))/(2*d)
            use=(o.val&(rr<rad)).ravel(); U=NU[:,use]; C=U.T@U/len(U); D=np.diag(C).copy(); C=.97*C+.03*np.diag(D)+np.eye(len(C))*.02*np.median(D); Ci=np.linalg.inv(C)*max(.2,(len(U)-len(C)-2)/len(U))
            T=np.array([S0.ravel()[use],dx.ravel()[use],dy.ravel()[use]]); Hm=T@Ci@T.T; v=T@Ci@I[use]; cov=np.linalg.inv(Hm); x=cov@v; a0=(T[0]@Ci@I[use])/Hm[0,0]; za=(T[0]@Ci@I[use])/np.sqrt(Hm[0,0])
            chi0=float(I[use]@Ci@I[use]-a0**2*Hm[0,0]); chi3=float(I[use]@Ci@I[use]-v@x)
            out['per'].append(dict(c=q.c,a=float(x[0]),a0=float(a0),ea0=float(1/np.sqrt(Hm[0,0])),z=float(za),I=I.reshape(shp),NUsd=NU.std(0).reshape(shp),S0=S0,S=S,x0=x0,y0=y0,chi0=chi0,chi3=chi3,npix=int(use.sum()),val=o.val,ap=q.ap,n=len(tk)))
            # b,c per unit a in sky frame, fixed a = common depth
            q.tmp=(T,Ci,I[use],U,q.M); 
            # centroid in the aperture used for the light curve
            A=(q.ap.ravel()>0)&(rr.ravel()<rad); s=S0.ravel()[A]; i_=I[A]; cs_=np.array([(s*xx.ravel()[A]).sum(),(s*yy.ravel()[A]).sum()])/s.sum(); 
            cen=lambda v:np.array([(v*xx.ravel()[A]).sum(),(v*yy.ravel()[A]).sum()])/v.sum()-cs_
            fk=np.array([cen(a0*s+n[A]) if (a0*s+n[A]).sum()>0.3*a0*s.sum() else [np.nan,np.nan] for n in NU]) if a0>0 else np.full((3,2),np.nan)
            ci=cen(i_); sk=q.M@ci; fs=(q.M@fk.T).T; cenl.append((q.c,sk,1.4826*np.nanmedian(np.abs(fs),0),float(np.nanmean(np.hypot(*fs.T)>=np.hypot(*sk))),len(tk)))
        # joint: common a (weighted), common sky offset (E,N): I = a_c S - a_c*(Dx dx + Dy dy) ; solve per campaign with linear terms and combine sky offsets by covariance
        def joint(Is):
            Hj=np.zeros((2,2)); gj=np.zeros(2); aa=[]
            for q,Iu in zip([q for q in own if hasattr(q,'tmp')],Is):
                T,Ci,_,U,M=q.tmp; Hm=T@Ci@T.T; v=T@Ci@Iu; cov=np.linalg.inv(Hm); x=cov@v; a=x[0]; aa.append(a)
                # offset p = -(b,c)/a ; its covariance = cov[1:,1:]/a^2 (a well measured)  ; note sign: S(x-dx)= S - dx*dS/dx and dx above is derivative with respect to the star's position => +b/a
                p=np.array([x[1],x[2]])/a; Cp=(cov[1:,1:]+np.outer(p,p)*cov[0,0]-np.outer(p,cov[0,1:])-np.outer(cov[0,1:],p))/a**2; sk=M@p; Cs=M@Cp@M.T
                if a<=0: continue
                W=np.linalg.inv(Cs); Hj+=W; gj+=W@sk
            if np.linalg.det(Hj)<=0: return np.array([np.nan]*2),np.full((2,2),np.nan),aa
            Cj=np.linalg.inv(Hj); return Cj@gj,Cj,aa
        qs=[q for q in own if hasattr(q,'tmp')]; off,Cj,aa=joint([q.tmp[2] for q in qs]); chi=float(off@np.linalg.inv(Cj)@off) if np.isfinite(off).all() else np.nan
        # planted fakes
        n=min(len(q.tmp[3]) for q in qs); FK=[]
        zs=[p['a0'] for p in out['per']]
        for j in range(n):
            o1,C1,a1=joint([max(z,0)*q.tmp[0][0]+q.tmp[3][j] for q,z in zip(qs,zs)]); FK.append((*o1, float(o1@np.linalg.inv(C1)@o1) if np.isfinite(o1).all() else np.nan))
        FK=np.array(FK); ok=np.isfinite(FK).all(1)&(np.hypot(FK[:,0],FK[:,1])<30); eE,eN=[1.4826*np.median(np.abs(FK[ok,k]-np.median(FK[ok,k]))) for k in (0,1)]; R=np.hypot(*off); pr=float((np.hypot(FK[ok,0],FK[ok,1])>=R).mean()) if ok.sum() else np.nan; pc=float((FK[ok,2]>=chi).mean()) if ok.sum() else np.nan
        for q in own:
            if hasattr(q,'tmp'): del q.tmp
        u=off/R if R>0 else np.array([1,0]); er=float(np.sqrt((u[0]*eE)**2+(u[1]*eN)**2)); z=float(np.sqrt(sum(max(p['z'],0)**2 for p in out['per'])))
        out.update(E=float(off[0]),N=float(off[1]),eE=float(eE),eN=float(eN),R=float(R),eR=er,chi=chi,p_r=pr,p_chi=pc,z=z,cen=cenl,frac=float(ok.mean()))
        print(f"#{r.no} {e} P={P}: z at star "+' '.join(f"c{p['c']}:{p['z']:.1f}({p['a0']*1e6:.0f}+-{p['ea0']*1e6:.0f}ppm)" for p in out['per'])+f" | offset E{off[0]:+.1f}+-{eE:.1f} N{off[1]:+.1f}+-{eN:.1f}\" = {R:.1f}+-{er:.1f}\" chi2 {chi:.1f}/2 p(r) {pr:.3f} p(chi) {pc:.3f} (fit misfit star-only {'/'.join('%.0f'%p['chi0'] for p in out['per'])} with shift {'/'.join('%.0f'%p['chi3'] for p in out['per'])} pix {'/'.join(str(p['npix']) for p in out['per'])}) | plain centroid "+' '.join(f"c{c}: E{s[0]:+.1f}+-{es[0]:.1f} N{s[1]:+.1f}+-{es[1]:.1f}\" p {p:.2f}" for c,s,es,p,_ in cenl),flush=True)
        if keep: pickle.dump(out,open(f"{B}out/tay{r.no}.pkl",'wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: go(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
