"""the same dips with other apertures, trend stiffness, strength of the correction; and brightenings of the same strength"""
from meas import *
import itertools
def go(i,extra=()):
    l=line(i); D=dips_of(l.e)+[(x,l.dur,0) for x in extra]; R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); 
    for c in l.camps:
        X=[x for x in list(l.tt)+list(extra) if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1]
        if not X: continue
        o=load(l.e,c); roll(o); g=o.g0; t=o.t[g]; mask=near(t,D,0.02); cx,cy=R[c]['meta']['cen']; bright=o.kp<11.5; res=[]; nd=max(2,int(round((t[-1]-t[0])/12.)))
        for r in ((99.,98.,97.) if bright else (1.7,2.3,3.0,4.0)):
            ap=aper(o,cx,cy,r); y=np.nansum(o.g[g]*ap,axis=(1,2)); y=y/np.median(y)-1; bk=(o.bkg-o.bkgs)[g]; bk=np.clip(bk/(1.4826*np.median(np.abs(bk))+1e-9),-8,8)[:,None]
            for nm in ('PLD','ROLL'):
                for nn in ((nd,max(1,nd//2)) if nm=='PLD' else ((nd,4),(2*nd,4))):
                    if nm=='PLD': A1,w1,A2=plddes(o,ap,g,nn)
                    for dt in (dtset(l.dur)[0],dtset(l.dur)[2]):
                        S=spl(t,dt)
                        for lam in ((1e-3,1e-1) if nm=='PLD' else (0,)):
                            if nm=='PLD': A=np.hstack([S,bk,A1,A2]); pen=np.r_[np.zeros(S.shape[1]+1),lam*w1,np.full(A2.shape[1],8*lam)]
                            else: A=np.hstack([S,bk,rolldes(t,o.s[g],o.b[g],*nn)]); pen=np.zeros(A.shape[1])
                            gd,sg,_=clip(y,A,pen,mask); q=Cv(); q.t=t;q.y=y;q.A=A;q.pen=pen;q.good=gd;q.mask=mask;q.sg=sg; s=scanit(q,l.dur,D,step=0.02); res.append((nm,[(-s.N[at(s,x)]/s.D[at(s,x)],s.z[at(s,x)]/s.sd if s.D[at(s,x)]>.2*s.full else np.nan) for x in X]))
        for k,x in enumerate(X):
            s=f'{i} {l.e} C{c} {x:.2f}:'
            for nm in ('PLD','ROLL'):
                d=np.array([v[k][0] for n,v in res if n==nm]); z=np.array([v[k][1] for n,v in res if n==nm]); j=np.isfinite(z); s+=f" {nm} {j.sum()} settings: depth {f0(np.min(d[j]))}..{f0(np.median(d[j]))}..{f0(np.max(d[j]))} ppm, z {z[j].min():.1f}..{np.median(z[j]):.1f}..{z[j].max():.1f} |" if j.any() else f' {nm} -'
            print(s,flush=True)
        q=R[c]['PLD']; zb=0;nb=0; L=[]
        for f in (0.7,1.,1.4):
            s=scanit(q,l.dur*f,D); L.append((s.z[s.m]/s.sd)); 
        zmin=min(abs((lambda s: s.z[at(s,x)]/s.sd)(scanit(q,l.dur,D))) for x in X); a=np.concatenate(L); print(f'     brightenings: strongest z {-a.min():.1f}, strongest other dip z {a.max():.1f} (listed dip z {zmin:.1f})',flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        v=a.split(':')
        try: go(int(v[0]),[float(x) for x in v[1].split(',')] if len(v)>1 else ())
        except Exception:
            import traceback; traceback.print_exc()
