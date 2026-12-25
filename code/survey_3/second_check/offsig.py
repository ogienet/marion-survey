"""calibrated offset test: plant a fake dip (star's own PSF, depth as measured) at random other clocks, fit its place the same way; p = share of fakes that land as far (or gain as much) as the claim"""
import run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
import pickle
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def run(e,nn=400):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]; sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ex=EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]
    for q in own:
        q.G=gaia_px(q.o,e,EPOCH[q.c]); q.sc=scene(q.o,q.G,*ch[str(q.c)]['cen']); w=q.o.wcs.wcs; q.Mi=np.linalg.inv(np.array(w.pc)*np.array(w.cdelt)[:,None]*3600)
    ax_=np.arange(-16,16.01,1.0); EE,NN=np.meshgrid(ax_,ax_); g=np.c_[EE.ravel(),NN.ravel()]; i0=int(np.argmin(np.hypot(g[:,0],g[:,1])))
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=[s for j,s in enumerate(sigs) if j!=i]+ex; L=lcset(own,dur,oth) if oth else lcset(own,dur); so=nullscan(L,P,T0,dur); Tb=T0+so['claimr'][2]; dep=so['claimr'][0]; rng=np.random.default_rng(11); cl=[]
        while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
        Gobs=np.zeros(len(g)); Gs=np.zeros((nn,len(g)))
        for q,l in zip(own,L):
            f,shp=lossfun(q,l,dur); k,tk=events(P,Tb,l.tc[0],l.tc[-1]); I=f(tk); NU=np.zeros((nn,len(I)))
            for n,(P1,T1) in enumerate(cl):
                k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+0.03]
                if len(t1)==0: continue
                NU[n]=f(t1)*np.sqrt(len(t1)/max(len(tk),1))
            ps=q.sc['psf']; x0,y0=q.sc['x0'],q.sc['y0']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]; use=(q.o.val&((xx-x0)**2+(yy-y0)**2<5.5**2)).ravel(); U=NU[:,use]; C=U.T@U/len(U); d=np.diag(C).copy(); C=0.97*C+0.03*np.diag(d)+np.eye(len(C))*0.02*np.median(d); Ci=np.linalg.inv(C)*(len(U)-len(C)-2)/len(U)
            D=(q.Mi@g.T).T; M=np.array([ps(x0+a,y0+b).ravel()[use] for a,b in D]); W=M@Ci; bb=(W*M).sum(1); ok=bb>0.05*bb[i0]
            F0=dep*q.med/ (ps(x0,y0)*q.ap).sum()      # dip amplitude (e/s of full PSF) that gives the measured depth in the aperture
            A=W@I[use]; Gobs+=np.where(ok&(A>0),A*A/bb,0); base=F0*ps(x0,y0).ravel()[use]; As=(U+base)@W.T; Gs+=np.where(ok&(As>0),As*As/bb,0)
        j=int(np.argmax(Gobs)); off=np.hypot(*g[j]); js=Gs.argmax(1); os_=np.hypot(g[js,0],g[js,1]); dg=Gobs[j]-Gobs[i0]; ds=Gs.max(1)-Gs[:,i0]
        out=dict(off=float(off),E=float(g[j,0]),N=float(g[j,1]),dgain=float(dg),p_off=float((os_>=off-1e-6).mean()),p_gain=float((ds>=dg-1e-9).mean()),off68=float(np.percentile(os_,68)),off95=float(np.percentile(os_,95)),gstar=float(Gobs[i0]))
        print(f"#{r.no} {e} P={P}: best place E{out['E']:+.0f} N{out['N']:+.0f}\" = {off:.1f}\" from the star; gain at star {out['gstar']:.1f}, extra gain there {dg:.1f}; fakes planted on the star land within {out['off68']:.1f}\" (68%) / {out['off95']:.1f}\" (95%); p(offset) {out['p_off']:.3f} p(extra gain) {out['p_gain']:.3f}",flush=True); pickle.dump(out,open(f"{B}out/offsig{r.no:02d}.pkl",'wb'))
if __name__=='__main__':
    for e in [int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]:
        if e in (238932751,): continue
        T=time.time()
        try: run(e)
        except Exception as ex:
            import traceback; traceback.print_exc()
