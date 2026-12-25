"""closer look at the place: grid of places with a hybrid template (star's real image + model difference), for several pixel sets, halves of the data, and template lengths; calibrated by fakes planted on the star.
usage: pos3.py no[:dur_factor] ..."""
import run_sig as rs
from run_sig import *
from pixels import scene
from place2 import evfun,mean_loss,cinv,REG,EX
import pickle
def go(no,fd=1.0,phase=0.0,nn=400,blend=False):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24*fd; sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24*(fd if x.no==no else 1)) for x in rows]; ex=EX.get(e,[]); oth=[s for x,s in zip(rows,sigs) if x.no!=no]+ex
    if phase: sigs=sigs+[(P,T0+phase*P,dur)]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset(own,dur,oth) if oth else lcset(own,dur); LM=lcset(own,dur,sigs+ex); so=nullscan(L,P,T0,dur); Tb=T0+so['claimr'][2]+phase*P
    for q in own: q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*ch[str(q.c)]['cen']); w=q.o.wcs.wcs; q.M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; q.Mi=np.linalg.inv(q.M)
    ax_=np.arange(-9,9.01,0.5); EE,NN=np.meshgrid(ax_,ax_); g=np.c_[EE.ravel(),NN.ravel()]; i0=int(np.argmin(np.hypot(*g.T)))
    for rad in (2.4,3.0,3.6,4.4):
      for sub in (('all','first half','second half') if rad==3.6 else ('all',)):
        Go=np.zeros(len(g)); Gs=None; info=[]; NBs=[]; A0=[]
        for q,l,lm in zip(own,L,LM):
            o=q.o; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; ps=q.sc['psf']; x0,y0=q.sc['x0'],q.sc['y0']; G=q.G; Fg=q.sc['Fg']; fr=q.sc['free']; F0=q.sc['co'][0]; rr=np.hypot(xx-x0,yy-y0)
            k,tk=events(P,Tb,l.tc[0],l.tc[-1]); 
            if sub=='first half': tk=tk[:len(tk)//2] if len(own)==1 else (tk if q is own[0] else tk[:0])
            if sub=='second half': tk=tk[len(tk)//2:] if len(own)==1 else (tk if q is not own[0] else tk[:0])
            if len(tk)==0: continue
            wt=np.zeros(len(l.t))
            for a in tk: wt+=tmpl(l.t,a,dur)
            if wt.sum()==0: continue
            idx=np.where(q.g)[0][l.good]; m=wt>0; S=np.nansum(o.g[idx[m]]*wt[m][:,None,None],0)/wt[m].sum(); S=np.where(o.val,S,0); nb=np.zeros((ny,nx))
            for j in range(1,len(G)):
                X=G.px[j]+q.sc['shift'][0]; Y=G.py[j]+q.sc['shift'][1]
                if not(-3<X<nx+3 and -3<Y<ny+3) or np.hypot(X-x0,Y-y0)<0.9: continue
                amp=q.sc['co'][fr.index(j)] if j in fr else Fg[j]*max(F0,0)
                if amp>0: nb+=amp*ps(X,Y)
            S0=np.where(rr<4.6,S-nb-q.sc['co'][-1],0); use=(o.val&(rr<rad)).ravel()
            if blend: S0=max(F0,1)*ps(x0,y0)
            amp=(S0*ps(x0,y0)).sum()/(ps(x0,y0)**2).sum()
            ev=evfun(q,l,dur); evm=evfun(q,lm,dur); tt=np.arange(lm.tc[0]+.15,lm.tc[-1]-.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,sigs+ex,dur/2+.03)]; N,D=evm(tt); ok=D>0.5*lm.full; Z=(-N[ok]/np.sqrt(D[ok])[:,None])[:,use]; blk=np.floor(tt[ok]/2.0).astype(int)%2; s=S0.ravel()[use]; best=None
            for reg in REG:
                a_=np.zeros(len(Z))
                for p in (0,1): tr=Z[blk!=p]; Ci=cinv(tr.T@tr/len(tr),reg,1e9); w=Ci@s/(s@Ci@s); a_[blk==p]=Z[blk==p]@w
                sc=1.4826*np.median(np.abs(a_-np.median(a_)))
                if best is None or sc<best[0]: best=(sc,reg)
            C=Z.T@Z/len(Z); I,n,Dt=mean_loss(ev,tk,l.full)
            if I is None: continue
            Ci=cinv(C,best[1],1e9)*Dt; tm=[]
            for a,b in (q.Mi@g.T).T: tm.append((S0+amp*(ps(x0+a,y0+b)-ps(x0,y0)) if np.hypot(a,b)<1.3 and not blend else amp*ps(x0+a,y0+b)).ravel()[use])
            tm=np.array(tm); W=tm@Ci; bb=(W*tm).sum(1); okk=bb>0.05*bb[i0]; A=W@I[use]; Go+=np.where(okk&(A>0),A*A/bb,0); a0=A[i0]/bb[i0]; A0.append((a0,bb[i0]))
            rng=np.random.default_rng(12); NU=[]
            for _ in range(nn):
                P1=P*(1+rng.uniform(-.12,.12)); T1=T0+rng.uniform(0,P1); k,t1=events(P1,T1,l.tc[0],l.tc[-1]); t1=t1[~in_dips(t1,[(P,Tb,dur)]+([(P,T0,dur)] if phase else []),dur/2+.03)]; J,n1,D1=mean_loss(ev,t1,l.full) if len(t1) else (None,0,0); NU.append(J[use]*np.sqrt(D1/Dt) if J is not None else np.zeros(use.sum()))
            info.append((W,bb,okk,np.array(NU),tm,I[use],Ci,q))
        a0=sum(a*b for a,b in A0)/sum(b for a,b in A0); Gs=np.zeros((nn,len(g)))
        for W,bb,okk,NU,tm,_,_,_ in info: As=(NU+max(a0,0)*tm[i0])@W.T; Gs+=np.where(okk&(As>0),As*As/bb,0)
        j=int(np.argmax(Go)); off=float(np.hypot(*g[j])); dg=Go[j]-Go[i0]; js=Gs.argmax(1); os_=np.hypot(g[js,0],g[js,1]); ds=Gs.max(1)-Gs[:,i0]; WW=np.exp((Go-Go.max())/2); WW/=WW.sum(); mE,mN=(WW*g[:,0]).sum(),(WW*g[:,1]).sum(); sE,sN=np.sqrt((WW*(g[:,0]-mE)**2).sum()),np.sqrt((WW*(g[:,1]-mN)**2).sum())
        s=f"#{no} length {dur*24:.1f} h{' phase %.2f'%phase if phase else ''}, pixels within {rad} px, {sub}: depth at star {f0(a0)} (z {np.sqrt(Go[i0]):.1f}); best place E{g[j,0]:+.1f} N{g[j,1]:+.1f}\", mean E{mE:+.1f}+-{sE:.1f} N{mN:+.1f}+-{sN:.1f}, gain over star {dg:.1f}; fakes on star reach that gain {np.mean(ds>=dg-1e-9):.3f}, that far {np.mean(os_>=off-1e-6):.3f}"
        G=own[0].G; ra0,de0=G.ra[0],G.dec[0]
        for k in range(1,len(G)):
            E=(G.ra[k]-ra0)*np.cos(np.radians(de0))*3600; N=(G.dec[k]-de0)*3600
            if np.hypot(E,N)<9 and G.phot_g_mean_mag[k]-G.phot_g_mean_mag[0]<9:
                jn=int(np.argmin(np.hypot(g[:,0]-E,g[:,1]-N))); dn=Go[jn]-Go[i0]; pstar=np.mean(Gs[:,jn]-Gs[:,i0]>=dn); An=np.zeros(nn); Gn=np.zeros((nn,2))
                an=sum(W[jn]@I_ for W,bb,okk,NU,tm,I_,Ci,q in info)/sum(bb[jn] for W,bb,*_ in info)
                for W,bb,okk,NU,tm,I_,Ci,q in info:
                    X=(NU+max(an,0)*tm[jn]); 
                    for m_,kk in enumerate((jn,i0)): A_=X@W[kk]; Gn[:,m_]+=np.where(A_>0,A_*A_/bb[kk],0)
                pn=np.mean(Gn[:,0]-Gn[:,1]<=dn); s+=f" | Gaia star {np.hypot(E,N):.1f}\" (E{E:+.1f} N{N:+.1f} dG{G.phot_g_mean_mag[k]-G.phot_g_mean_mag[0]:+.1f}): gain over target {dn:+.1f}, fakes on target reach it {pstar:.3f}, fakes on that star as low {pn:.3f}"
        print(s,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        p=a.split(':'); 
        try: go(int(p[0]),float(p[1]) if len(p)>1 and p[1] else 1.0,float(p[2]) if len(p)>2 and p[2] else 0.0,blend=len(p)>3)
        except Exception as ex:
            import traceback; traceback.print_exc()
