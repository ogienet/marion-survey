"""where the light is lost: difference image of all dips of a line, fitted by (star image) + shift terms with the full pixel covariance of single events at other times.
errors and p from the same dip planted ON the star at other times.  neighbours: is the loss better described by a listed neighbour (EPIC positions from the EVEREST headers)?"""
from vl import *
import json
from analyse import scene, gaia_px, EPOCH, load_tpf, roll_pos, satcols, robust_fit, design
class Ev: pass
def cum(t,R,Q):
    e=Ev(); n=len(t); e.t=t; e.st=t-EXPO/2; e.R=R; e.Q=Q; e.CR=np.vstack([np.zeros(R.shape[1]),np.cumsum(R,0)]); e.CQ=np.vstack([np.zeros(Q.shape[1]),np.cumsum(Q,0)]); return e
def evs(e,tc,dur):
    n=len(e.t)
    def at(x): i=np.searchsorted(e.st,x,side='right')-1; p=np.where(i>=0,np.clip((x-e.st[np.clip(i,0,n-1)])/EXPO,0,1),0.); return np.clip(i,0,n-1),p
    i0,p0=at(tc-dur/2); i1,p1=at(tc+dur/2); N=(e.CR[i1]+p1[:,None]*e.R[i1])-(e.CR[i0]+p0[:,None]*e.R[i0]); q=(e.CQ[i1]+p1[:,None]*e.Q[i1])-(e.CQ[i0]+p0[:,None]*e.Q[i0]); S1=(i1+p1)-(i0+p0); D=S1-p0*(1-p0)-p1*(1-p1)-(q*q).sum(1); return N,D
def cinv(C,reg): D=np.diag(C); return np.linalg.inv((1-reg)*C+reg*np.diag(D)+np.eye(len(C))*reg*np.median(D))
def run(e,S=None,nn=400,only=None,rad=3.6):
    S=S or Star(e); CH=json.load(open(f'{B}out/choice_{e}.json'))[str(e)]; rows=lines(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; ex=extra(e); CAM={}
    for c in S.cs:
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); h=CH[str(c)]; q=S.CV[c]['ROLL']; sc=scene(o,G,*h['cen']); w=o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; CAM[c]=(o,G,q,sc,M,np.linalg.inv(M))
    for i,r in enumerate(rows):
        if only and r.no not in only: continue
        R=pickle.load(open(f'{B}out/ev{r.no}.pkl','rb')); P,T0,dur=R['P'],R['T'],R['dur']; cut=R['cut']; per=[]; rng=np.random.default_rng(5)
        for c in S.cs:
            o,G,q,sc,M,Mi=CAM[c]; g,_,_=regood(q,sigs)
            if len(cut): g=g&~in_dips(q.t,cut,.03)
            Q=orth(q.A[g]); t=q.t[g]; idx=np.where(o.g0)[0][g]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; x0,y0=sc['x0'],sc['y0']; rr=np.hypot(xx-x0,yy-y0); use=(o.val&(rr<rad)).ravel(); Y=np.nan_to_num(o.g[idx].reshape(len(idx),-1)[:,use]); Rr=Y-Q@(Q.T@Y)
            sg=1.4826*np.median(np.abs(Rr),0)+1e-9; ww=np.sqrt(np.mean(np.clip(np.abs(Rr)/sg,0,50)**2,1)); bad=ww>8; Rr[bad]*=(8/ww[bad])[:,None]; E=cum(t,Rr,Q); fl=full(dur)
            k,tk=events(P,T0,t[0],t[-1]); 
            if not len(tk): continue
            N,D=evs(E,tk,dur); ok=D>.25*fl
            if not ok.any(): continue
            I=-N[ok].sum(0)/D[ok].sum(); Dt=D[ok].sum(); ps=sc['psf']; F0=sc['co'][0]; med=np.where(o.val,o.img,0); nb=np.zeros((ny,nx)); fr=sc['free']; Fg=sc['Fg']
            for j in range(1,len(G)):
                X=G.px[j]+sc['shift'][0]; YY=G.py[j]+sc['shift'][1]
                if not(-3<X<nx+3 and -3<YY<ny+3): continue
                amp=sc['co'][fr.index(j)] if j in fr else Fg[j]*max(F0,0)
                if amp>0: nb+=amp*ps(X,YY)
            S0=np.where(rr<4.2,med-nb-sc['co'][-1],0); s=S0.ravel()[use]; d=.3; amp=(S0*ps(x0,y0)).sum()/(ps(x0,y0)**2).sum(); dx=amp*(ps(x0+d,y0)-ps(x0-d,y0))/(2*d); dy=amp*(ps(x0,y0+d)-ps(x0,y0-d))/(2*d); T=np.array([s,dx.ravel()[use],dy.ravel()[use]])
            tt=np.arange(t[0]+.15,t[-1]-.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,sigs+ex,dur/2+.04)]; N1,D1=evs(E,tt,dur); k1=D1>.5*fl; Z=-N1[k1]/np.sqrt(D1[k1])[:,None]; tz=tt[k1]; blk=np.floor(tz/2.).astype(int)%2; best=None
            for reg in (.03,.01,.003,.001):
                a_=np.zeros(len(Z))
                for p in (0,1): Ci=cinv(np.cov(Z[blk!=p].T),reg); v=Ci@s/(s@Ci@s); a_[blk==p]=Z[blk==p]@v
                sd=1.4826*np.median(np.abs(a_-np.median(a_)))
                if best is None or sd<best[0]: best=(sd,reg)
            Ci=cinv(np.cov(Z.T),best[1])*Dt; NU=[]
            for _ in range(nn): j=rng.choice(len(Z),int(ok.sum()),replace=False); wgt=np.sqrt(D1[k1][j]); I1=(Z[j]*wgt[:,None]).sum(0)/(wgt**2).sum()*np.sqrt((wgt**2).sum()/Dt); NU.append(I1)
            per.append(dict(c=c,T=T,Ci=Ci,I=I,NU=np.array(NU),Mi=Mi,ps=ps,x0=x0,y0=y0,amp=amp,S0=S0,use=use,shape=(ny,nx),n=int(ok.sum()),G=G,sh=sc['shift'],F0=F0,sat=len(satcols(o))))
        if not per: print(f"#{r.no} no light"); continue
        def joint(Is,pp=None):
            H=np.zeros((3,3)); v=np.zeros(3)
            for p,I in zip(pp or per,Is): Mi=p['Mi']; T=p['T']; TS=np.array([T[0],T[1]*Mi[0,0]+T[2]*Mi[1,0],T[1]*Mi[0,1]+T[2]*Mi[1,1]]); H+=TS@p['Ci']@TS.T; v+=TS@p['Ci']@I
            x=np.linalg.solve(H,v); return x[0],x[1]/x[0],x[2]/x[0],float(v@x-v[0]**2/H[0,0])
        def amp0(Is): return sum(p['T'][0]@p['Ci']@I for p,I in zip(per,Is))/sum(p['T'][0]@p['Ci']@p['T'][0] for p in per)
        Io=[p['I'] for p in per]; a0=amp0(Io); aN=np.std([amp0([p['NU'][j] for p in per]) for j in range(nn)]); x=joint(Io); pl=lambda j,ap: [p['NU'][j]+ap*p['T'][0] for p in per]
        F=np.array([joint(pl(j,max(a0,1e-9))) for j in range(nn)]); F=F[np.hypot(F[:,1],F[:,2])<30]; eE,eN=[1.4826*np.median(np.abs(F[:,k]-np.median(F[:,k]))) for k in (1,2)]; Rr_=np.hypot(x[1],x[2]); u=np.array([x[1],x[2]])/max(Rr_,1e-9); eR=np.hypot(u[0]*eE,u[1]*eN); pR=(np.hypot(F[:,1],F[:,2])>=Rr_).mean() if len(F) else np.nan; pc=(F[:,3]>=x[3]).mean() if len(F) else np.nan
        out=dict(no=int(r.no),a0=a0,ea=aN,E=x[1],N=x[2],eE=eE,eN=eN,R=Rr_,eR=eR,pR=pR,pchi=pc,sat=max(p['sat'] for p in per),camp={p['c']:joint([p['I']],[p])[:3] for p in per}); G=per[0]['G']; H=[]
        for k in range(1,len(G)):
            Es=(G.ra[k]-G.ra[0])*np.cos(np.radians(G.dec[0]))*3600; Ns=(G.dec[k]-G.dec[0])*3600; sp=np.hypot(Es,Ns); dg=G.phot_g_mean_mag[k]-G.phot_g_mean_mag[0]
            if sp>26: continue
            t=[]
            for p in per: ddx,ddy=p['Mi']@np.array([Es,Ns]); z=(p['S0']+p['amp']*(p['ps'](p['x0']+ddx,p['y0']+ddy)-p['ps'](p['x0'],p['y0'])) if np.hypot(ddx,ddy)<1.0 else p['amp']*p['ps'](p['x0']+ddx,p['y0']+ddy)); t.append(z.ravel()[p['use']])
            def gn(Is,tm): A=sum(b@p['Ci']@I for p,I,b in zip(per,Is,tm)); B_=sum(b@p['Ci']@b for p,b in zip(per,tm)); return (A*A/B_ if A>0 else 0.),A/B_
            g0=gn(Io,[p['T'][0] for p in per]); g1=gn(Io,t); f0_=np.array([gn(pl(j,max(a0,1e-9)),[p['T'][0] for p in per])[0]-gn(pl(j,max(a0,1e-9)),t)[0] for j in range(nn)]); f1=np.array([(lambda Is: gn(Is,[p['T'][0] for p in per])[0]-gn(Is,t)[0])([p['NU'][j]+max(g1[1],1e-9)*b for p,b in zip(per,t)]) for j in range(nn)]); dc=g0[0]-g1[0]
            H.append(dict(sep=float(sp),dm=float(dg),dchi=float(dc),p_star=float((f0_<=dc).mean()),p_nb=float((f1>=dc).mean()),need=float(g1[1]*10**(.4*dg))))
        out['H']=H; pickle.dump(dict(out,img=[(p['c'],p['I'],p['use'],p['shape'],p['S0'],p['x0'],p['y0'],p['NU'].std(0)) for p in per]),open(f'{B}out/cen{r.no}.pkl','wb'))
        print(f"#{r.no} {e} P {P:.3f}: loss on the star {f0(a0)}+-{f0(aN)} ppm ({a0/aN:.1f}s); offset E {x[1]:+.1f}+-{eE:.1f} N {x[2]:+.1f}+-{eN:.1f} = {Rr_:.1f}+-{eR:.1f}\" p {pR:.2f} chi {x[3]:.1f} p {pc:.2f}"+(' SATURATED' if out['sat'] else '')+' | '+' '.join(f"C{p['c']}(n{p['n']}): {f0(v[0])} E{v[1]:+.1f} N{v[2]:+.1f}" for p,v in zip(per,out['camp'].values()))+' | neighbours '+(' '.join(f"[{h['sep']:.1f}\" dKp{h['dm']:+.1f}: star better by chi2 {h['dchi']:+.1f}, p_star {h['p_star']:.2f} p_neighbour {h['p_nb']:.3f}, would need {h['need']*100:.2f}%]" for h in H) or 'none within 26"'),flush=True)
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',flush=True)
