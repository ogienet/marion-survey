"""Where is the light lost?  Loss image per pixel at the claimed clock, noise covariance from ~400 random other clocks (same star, same
basis); GLS amplitude of the star's own PSF placed anywhere on the sky; campaigns added on a common sky grid."""
import run_sig as rs
from run_sig import *
from pixels import scene, gaia_px
import pickle, io, contextlib
def lossfun(q,L,dur):
    o=q.o; idx=np.where(q.g)[0][L.good]; cube=o.g[idx]; ny,nx=cube.shape[1:]; Y=cube.reshape(len(idx),-1); Y=np.where(np.isfinite(Y),Y,0)
    R=Y-L.Q@(L.Q.T@Y); sg=1.4826*np.median(np.abs(R),0)+1e-9; R=np.clip(R,-6*sg,6*sg)
    def loss(tk):
        tk=np.asarray(tk); tk=tk[(tk>L.tc[0])&(tk<L.tc[-1])]; num=np.zeros(R.shape[1]); den=0.
        for a in tk:
            i0,i1=np.searchsorted(L.t,[a-dur/2-EXPO,a+dur/2+EXPO]); 
            if i1<=i0: continue
            s=tmpl(L.t[i0:i1],a,dur); qs=L.Q[i0:i1].T@s; num+=s@R[i0:i1]; den+=s@s-qs@qs
        return -num/den if den>0 else np.zeros(R.shape[1])
    return loss,(ny,nx)
def run(e,nos=None,nn=400,verbose=True):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; out={}
    for q in own:
        q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*ch[str(q.c)]['cen'])
        w=q.o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]; q.M=M*3600 # pixel -> (E,N) arcsec
        q.Mi=np.linalg.inv(q.M)
    step=1.0; ax_=np.arange(-22,22.01,step); EE,NN=np.meshgrid(ax_,ax_); 
    for i,r in enumerate(rows):
        if nos and r.no not in nos: continue
        P,T0,dur=sigs[i]; L=lcset(own,dur)
        so=nullscan(L,P,T0,dur); Tb=T0+so['claimr'][2]; tot=np.zeros(EE.shape); tot0=0; per=[]; GA=None
        rng=np.random.default_rng(5); cl=[]
        while len(cl)<nn:
            P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); cl.append((P1,T1))
        for q,l in zip(own,L):
            f,shp=lossfun(q,l,dur); k,tk=events(P,Tb,l.tc[0],l.tc[-1]); I=f(tk); NU=[]
            for P1,T1 in cl:
                k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+0.03]
                if len(t1)<max(1,0.5*len(tk)): continue
                NU.append(f(t1)*np.sqrt(len(t1)/max(len(tk),1)))
            NU=np.array(NU); x0,y0=q.sc['x0'],q.sc['y0']; ps=q.sc['psf']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]
            use=(q.o.val&((xx-x0)**2+(yy-y0)**2<5.5**2)).ravel(); U=NU[:,use]; C=U.T@U/len(U); lam=0.02*np.trace(C)/len(C); d=np.diag(C).copy()
            C=0.97*C+0.03*np.diag(d)+np.eye(len(C))*0.02*np.median(d); Ci=np.linalg.inv(C)*max(0.2,(len(U)-len(C)-2)/len(U)); v=I[use]
            def gain(dE,dN,q=q,ps=ps,x0=x0,y0=y0,use=use,Ci=Ci,v=v):
                dx,dy=q.Mi@np.array([dE,dN]); m=ps(x0+dx,y0+dy).ravel()[use]; a=m@Ci@v; b=m@Ci@m; return a,b
            A=np.zeros(EE.shape);BB=np.zeros(EE.shape)
            for a_ in range(EE.shape[0]):
                for b_ in range(EE.shape[1]): A[a_,b_],BB[a_,b_]=gain(EE[a_,b_],NN[a_,b_])
            a0,b0=gain(0,0); F0=q.sc['co'][0]; per.append(dict(c=q.c,amp=a0/b0,err=1/np.sqrt(b0),z=a0/np.sqrt(b0),depth=a0/b0/F0,F0=F0,A=A,B=BB,q=q,I=I.reshape(shp),shp=shp,gain=gain,x0=x0,y0=y0))
        # joint: common fractional depth scale -> let each campaign have its own amplitude>=0
        G=sum(np.where(p['A']>0,p['A']**2/np.maximum(p['B'],1e-12),0)*(p['B']>0.02*p['gain'](0,0)[1]) for p in per); g0=sum(max(p['gain'](0,0)[0],0)**2/p['gain'](0,0)[1] for p in per)
        j=np.unravel_index(np.argmax(G),G.shape); best=(EE[j],NN[j]); 
        # uncertainty: weighted by exp((G-Gmax)/2)
        W=np.exp((G-G.max())/2); W/=W.sum(); mE,mN=(W*EE).sum(),(W*NN).sum(); sE,sN=np.sqrt((W*(EE-mE)**2).sum()),np.sqrt((W*(NN-mN)**2).sum())
        s=f"#{r.no} {e}: "+' '.join(f"c{p['c']} z={p['z']:.1f} depth {p['depth']*1e6:.0f}" for p in per)+f" | gain at star {g0:.1f}, best {G.max():.1f} at E{best[0]:+.0f} N{best[1]:+.0f}\"; mean offset E{mE:+.1f}+-{sE:.1f} N{mN:+.1f}+-{sN:.1f}\" -> {np.hypot(mE,mN):.1f}\""
        # neighbours
        gs=per[0]['q'].G; H=[]
        ra0,de0=gs.ra[0],gs.dec[0]
        for k in range(1,len(gs)):
            dE=(gs.ra[k]-ra0)*np.cos(np.radians(de0))*3600; dN=(gs.dec[k]-de0)*3600
            if np.hypot(dE,dN)>28: continue
            gg=0; need=[]
            for p in per:
                a,b=p['gain'](dE,dN)
                if a>0 and b>0.005*p['gain'](0,0)[1]: gg+=a*a/b; need.append(a/b/(p['F0']*p['q'].sc['Fg'][k]))
            H.append((round(float(np.hypot(dE,dN)),1),round(float(gs.phot_g_mean_mag[k]-gs.phot_g_mean_mag[0]),1),round(float(gg),1),[round(float(x)*100,1) for x in need]))
        H.sort(key=lambda h:-h[2]); s+=' | neighbours (sep,dG,gain,needed depth %): '+(' '.join(str(h) for h in H[:5]) if H else 'none in Gaia <28"')
        print(s,flush=True); out[int(r.no)]=dict(txt=s,off=(mE,mN,sE,sN),g0=g0,gmax=float(G.max()),H=H,per=[{k:p[k] for k in ('c','amp','err','z','depth','I','x0','y0')} for p in per],G=G)
        pickle.dump(out[int(r.no)],open(f"{B}out/where{r.no:02d}.pkl",'wb'))
    return out
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
    for e in want:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
