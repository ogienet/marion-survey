"""second, sharper pixel test.
(1) pixel weights: the star's own mean image against the pixel covariance of single events at other times (claimed dips of all lines of the star cut out); the strength of regularisation is chosen by
    cross-validation between alternate 2-day blocks, blind to the claims.  -> an own light curve with the least noise, tested on shifted clocks as usual
(2) place: loss image at the claimed clock = a*S + shift terms -> offset E,N; errors and p from the same dip planted ON the star at other clocks
(3) every Gaia star near by: is the loss image better described by that star?  delta chi2 calibrated by fakes planted on the star and by fakes planted on the neighbour"""
import run_sig as rs
from run_sig import *
from pixels import scene
import pickle
EX={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+"out/extra.json")).items()}
REG=(0.03,0.01,0.003,0.001,0.0003,0.0001)
def cinv(C,reg,n):
    D=np.diag(C); C=(1-reg)*C+reg*np.diag(D)+np.eye(len(C))*reg*np.median(D); return np.linalg.inv(C)*max(.2,(n-len(C)-2)/n)
def evfun(q,L,dur):
    o=q.o; idx=np.where(q.g)[0][L.good]; Y=o.g[idx].reshape(len(idx),-1); Y=np.where(np.isfinite(Y),Y,0); R=Y-L.Q@(L.Q.T@Y)
    # clip cadences (all pixels together) whose aperture-free pixel vector is wild, not single pixels: keeps the pixel to pixel cancellation of motion
    sg=1.4826*np.median(np.abs(R),0)+1e-9; w=np.sqrt(np.mean(np.clip(np.abs(R)/sg,0,50)**2,1)); bad=w>8; R[bad]*=(8/w[bad])[:,None]
    def ev(tk):
        N=np.zeros((len(tk),R.shape[1])); D=np.zeros(len(tk))
        for n,a in enumerate(tk):
            i0,i1=np.searchsorted(L.t,[a-dur/2-EXPO,a+dur/2+EXPO])
            if i1<=i0: continue
            s=tmpl(L.t[i0:i1],a,dur); qs=L.Q[i0:i1].T@s; N[n]=s@R[i0:i1]; D[n]=s@s-qs@qs
        return N,D
    return ev
def mean_loss(ev,tk,full):
    N,D=ev(tk); k=D>0.25*full
    return (-N[k].sum(0)/D[k].sum(),int(k.sum()),float(D[k].sum())) if k.any() else (None,0,0.)
def run(e,nos=None,nn=500,rad=3.6,keep=True,verbose=True):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ex=EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]
    for q in own: q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*ch[str(q.c)]['cen']); w=q.o.wcs.wcs; q.M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; q.Mi=np.linalg.inv(q.M)
    ret={}
    for i,r in enumerate(rows):
        if nos and r.no not in nos: continue
        P,T0,dur=sigs[i]; oth=others(sigs,i,ex); L=lcset(own,dur,oth) if oth else lcset(own,dur); so=nullscan(L,P,T0,dur); Tb=T0+so['claimr'][2]
        LM=lcset(own,dur,sigs+ex); W=[]; out=dict(no=int(r.no),e=e,per=[])
        for q,l,lm in zip(own,L,LM):
            o=q.o; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; ps=q.sc['psf']; x0,y0=q.sc['x0'],q.sc['y0']; F0=q.sc['co'][0]; G=q.G; Fg=q.sc['Fg']; fr=q.sc['free']; rr=np.hypot(xx-x0,yy-y0)
            k,tk=events(P,Tb,l.tc[0],l.tc[-1]); wt=np.zeros(len(l.t))
            for a in tk: wt+=tmpl(l.t,a,dur)
            if wt.sum()<=0: continue
            idx=np.where(q.g)[0][l.good]; m=wt>0; S=np.nansum(o.g[idx[m]]*wt[m][:,None,None],0)/wt[m].sum(); S=np.where(o.val,S,0); nb=np.zeros((ny,nx))
            for j in range(1,len(G)):
                X=G.px[j]+q.sc['shift'][0]; Y=G.py[j]+q.sc['shift'][1]
                if not(-3<X<nx+3 and -3<Y<ny+3) or np.hypot(X-x0,Y-y0)<0.9: continue
                amp=q.sc['co'][fr.index(j)] if j in fr else Fg[j]*(F0 if F0>0 else 0)
                if amp>0: nb+=amp*ps(X,Y)
            S0=np.where(rr<4.2,S-nb-q.sc['co'][-1],0); use=(o.val&(rr<rad)).ravel(); s=S0.ravel()[use]
            # single events at other times
            ev=evfun(q,l,dur); evm=evfun(q,lm,dur); tt=np.arange(lm.tc[0]+0.15,lm.tc[-1]-0.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,sigs+ex,dur/2+0.03)]; N,D=evm(tt); ok=D>0.5*lm.full; Z=(-N[ok]/np.sqrt(D[ok])[:,None])[:,use]; tz=tt[ok]; blk=np.floor(tz/2.0).astype(int)%2
            zsig=lambda C_,reg,v,n: None
            best=None
            for reg in REG:
                a_=np.zeros(len(Z))
                for p in (0,1):
                    tr=Z[blk!=p]; te=blk==p; Ci=cinv(tr.T@tr/len(tr),reg,1e9); w=Ci@s/(s@Ci@s); a_[te]=Z[te]@w
                sc=1.4826*np.median(np.abs(a_-np.median(a_)))
                if best is None or sc<best[0]: best=(sc,reg,float(np.std(a_)))
            C=Z.T@Z/len(Z); Ci=cinv(C,best[1],1e9); w=Ci@s/(s@Ci@s)
            # noise of the aperture curve on the same events, same units
            ap=(q.ap.ravel()>0)[use]; wa=ap/ s[ap].sum(); a_=Z@wa; sca=1.4826*np.median(np.abs(a_-np.median(a_)))
            wf=np.zeros(ny*nx); wf[use]=w; k_=Camp(); k_.__dict__.update(q.__dict__); fl=np.nan_to_num(o.g[q.g].reshape(q.g.sum(),-1)); y=fl@wf; k_.y=y-np.median(y); k_.med=1.; k_.good,k_.sg,k_.res=robust_fit(k_.y,k_.A,dn=DN.get(int(e),4.5)); W.append(k_)
            d=0.3; amp=(S0*ps(x0,y0)).sum()/(ps(x0,y0)**2).sum(); dx=amp*(ps(x0+d,y0)-ps(x0-d,y0))/(2*d); dy=amp*(ps(x0,y0+d)-ps(x0,y0-d))/(2*d); T=np.array([s,dx.ravel()[use],dy.ravel()[use]])
            I,n,Dt=mean_loss(ev,tk,l.full)
            if I is None: continue
            Cn=cinv(C,best[1],1e9)*Dt      # covariance of the mean loss = C/Dt
            out['per'].append(dict(c=q.c,q=q,l=l,ev=ev,T=T,Ci=Cn,I=I,use=use,n=n,tk=tk,S0=S0,amp=amp,x0=x0,y0=y0,reg=best[1],scat=best[0],scat_ap=sca,shape=(ny,nx),Dt=Dt))
        # fakes: other clocks
        rng=np.random.default_rng(12); cl=[]
        while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
        for p in out['per']:
            l=p['l']; NU=[]
            for P1,T1 in cl:
                k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+.03]; I,n,Dt=mean_loss(p['ev'],t1,l.full) if len(t1) else (None,0,0)
                NU.append(I*np.sqrt(Dt/p['Dt']) if I is not None and n>=max(1,0.5*p['n']) else np.full(p['S0'].size,np.nan))
            p['NU']=np.array(NU)
        good=np.all([np.isfinite(p['NU']).all(1) for p in out['per']],0)
        # common depth a (one number for all campaigns), and per campaign
        def amp_(Is):
            A=sum(p['T'][0]@p['Ci']@I[p['use']] for p,I in zip(out['per'],Is)); B_=sum(p['T'][0]@p['Ci']@p['T'][0] for p in out['per']); return A/B_
        def joint(Is):
            H=np.zeros((3,3)); v=np.zeros(3)
            for p,I in zip(out['per'],Is):
                Mi=p['q'].Mi; T=p['T']; TS=np.array([T[0],T[1]*Mi[0,0]+T[2]*Mi[1,0],T[1]*Mi[0,1]+T[2]*Mi[1,1]])   # derivative with respect to E,N in arcsec
                H+=TS@p['Ci']@TS.T; v+=TS@p['Ci']@I[p['use']]
            x=np.linalg.solve(H,v); return x[0],x[1]/x[0],x[2]/x[0],float(v@x-v[0]**2/H[0,0])
        Iobs=[p['I'] for p in out['per']]; a0=amp_(Iobs); aN=np.array([amp_([p['NU'][j] for p in out['per']]) for j in np.where(good)[0]]); ea=float(np.std(aN)); x=joint(Iobs)
        pl=[p['T'][0] for p in out['per']]; ff=[]
        def planted(j,tm): 
            Is=[]
            for p,t in zip(out['per'],tm): z=p['NU'][j].copy(); z[p['use']]+=max(a0,1e-9)*t; Is.append(z)
            return Is
        FK=np.array([joint(planted(j,pl)) for j in np.where(good)[0]]); g=np.hypot(FK[:,1],FK[:,2])<25; FK=FK[g]; eE,eN=[1.4826*np.median(np.abs(FK[:,k]-np.median(FK[:,k]))) for k in (1,2)]; R=float(np.hypot(x[1],x[2])); p_r=float((np.hypot(FK[:,1],FK[:,2])>=R).mean()); p_c=float((FK[:,3]>=x[3]).mean())
        u=np.array([x[1],x[2]])/max(R,1e-9); eR=float(np.hypot(u[0]*eE,u[1]*eN))
        # neighbours
        def tm_nb(p,E,N):
            dx,dy=p['q'].Mi@np.array([E,N]); ps=p['q'].sc['psf']; t=p['S0']+p['amp']*(ps(p['x0']+dx,p['y0']+dy)-ps(p['x0'],p['y0'])) if np.hypot(dx,dy)<1.3 else p['amp']*ps(p['x0']+dx,p['y0']+dy); return t.ravel()[p['use']]
        def gain(Is,tms):
            A=sum(t@p['Ci']@I[p['use']] for p,I,t in zip(out['per'],Is,tms)); B_=sum(t@p['Ci']@t for p,t in zip(out['per'],tms)); return (A*A/B_ if A>0 else 0.),A/B_,B_
        G=out['per'][0]['q'].G; gs=gain(Iobs,pl); H=[]; B0=gs[2]; ra0,de0=G.ra[0],G.dec[0]; jj=np.where(good)[0][:300]
        for k in range(1,len(G)):
            E=(G.ra[k]-ra0)*np.cos(np.radians(de0))*3600; N=(G.dec[k]-de0)*3600; sp=float(np.hypot(E,N)); dg=float(G.phot_g_mean_mag[k]-G.phot_g_mean_mag[0])
            if sp>27 or dg>9: continue
            t=[tm_nb(p,E,N) for p in out['per']]; gn=gain(Iobs,t)
            if gn[2]<0.002*B0: H.append(dict(sep=sp,E=float(E),N=float(N),dG=dg,seen=False)); continue
            dc=gs[0]-gn[0]; fs=np.array([ (lambda I_: gain(I_,pl)[0]-gain(I_,t)[0])(planted(j,pl)) for j in jj]); tn=[t_*max(gn[1],1e-9)/max(a0,1e-9) for t_ in t]; fnb=np.array([(lambda I_: gain(I_,pl)[0]-gain(I_,t)[0])(planted(j,tn)) for j in jj])
            need=gn[1]/10**(-0.4*dg); H.append(dict(sep=sp,E=float(E),N=float(N),dG=dg,seen=True,dchi=float(dc),p_star=float((fs<=dc).mean()),p_nb=float((fnb>=dc).mean()),need=float(need)))
        # light curve with the best weights
        LW=lcset(W,dur,oth) if oth else lcset(W,dur); st=stats(LW,P,T0,dur,600); gg=grp(dips(LW,P,T0+st['off'],st['rand_std'])); evl=dips(LW,P,T0+st['off'],st['rand_std'])
        s=f"#{r.no} {e} P={P}: best-weight curve {f0(st['depth'])}+-{f0(st['err'])} ({st['sig']:.1f}s zcal {st['zcalr']:.1f}) n {st['ndips']} deepest other {f0(st['deepest_other'])} rank {st['rankd']}/{st['n_other']} rand>= {st['rand_ge']}/600 | noise per dip best/aperture "+' '.join(f"c{p['c']}:{f0(p['scat']*np.sqrt(1/p['l'].full))}/{f0(p['scat_ap']*np.sqrt(1/p['l'].full))}(reg {p['reg']})" for p in out['per'])+f" | camp "+' '.join(f"{c}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for c,v in gg['camp'].items())+f" | odd/even {gg['oe']:.1f}s chi2 {gg['chi2']:.0f}/{gg['n']-1} pos {gg['npos']}/{gg['n']}"
        s+=f"\n     image fit: depth {f0(a0)}+-{f0(ea)} ({a0/ea:.1f}s); offset E{x[1]:+.1f}+-{eE:.1f} N{x[2]:+.1f}+-{eN:.1f}\" = {R:.1f}+-{eR:.1f}\" dchi2 {x[3]:.1f} p(r) {p_r:.3f} p(chi) {p_c:.3f} | neighbours: "+(' '.join(f"[{h['sep']:.1f}\" E{h['E']:+.1f} N{h['N']:+.1f} dG{h['dG']:+.1f} "+(f"chi2 star better by {h['dchi']:+.1f} p_star {h['p_star']:.3f} p_nb {h['p_nb']:.3f} needs {h['need']*100:.0f}%]" if h['seen'] else 'off the pixels]') for h in sorted(H,key=lambda h:(not h['seen'],h.get('dchi',0)))[:7]) or 'none')
        print(s,flush=True)
        if keep: pickle.dump(dict(no=int(r.no),e=e,st={k:st[k] for k in st if k!='N'},g=gg,ev=evl,a0=float(a0),ea=ea,E=float(x[1]),N=float(x[2]),eE=float(eE),eN=float(eN),R=R,eR=eR,p_r=p_r,p_c=p_c,dchi=x[3],H=H,scat=[(p['c'],p['scat'],p['scat_ap'],p['reg']) for p in out['per']],img=[(p['c'],p['I'].reshape(p['shape']),np.nanstd(p['NU'],0).reshape(p['shape']),p['S0'],p['x0'],p['y0']) for p in out['per']]),open(f"{B}out/pl2_{r.no}.pkl",'wb'))
        ret[int(r.no)]=(out,W,L)
    return ret
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'   -- {e} {time.time()-T:.0f}s',time.strftime('%H:%M:%S'),flush=True)
