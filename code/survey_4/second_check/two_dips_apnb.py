"""own curve (pixel shares) through small apertures on the target and on its bright neighbours: who loses the light, in e/s"""
from meas import *
from pics import nbrs
def cur(o,g,t,mask,ap,dur,D,X):
    y=np.nansum(o.g[g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; bk=(o.bkg-o.bkgs)[g]; bk=np.clip(bk/(1.4826*np.median(np.abs(bk))+1e-9),-8,8)[:,None]; best=None; nd=max(2,int(round((t[-1]-t[0])/12.)))
    A1,w1,A2=plddes(o,ap,g,nd)
    for dt in dtset(dur):
        S=spl(t,dt)
        for lam in (1e-3,1e-2,1e-1,1.):
            A=np.hstack([S,bk,A1,A2]); pen=np.r_[np.zeros(S.shape[1]+1),lam*w1,np.full(A2.shape[1],8*lam)]; gd,sg,_=clip(y,A,pen,mask); s=scat(t,y,A,pen,gd&~mask,dur,D)
            if best is None or s<best[0]: best=(s,A,pen,gd,dt,lam)
    q=Cv(); q.t=t;q.y=y;q.A=best[1];q.pen=best[2];q.good=best[3];q.mask=mask; r=[]
    for x in X:
        s=scanit(q,dur,D); j=at(s,x); r.append((-s.N[j]/s.D[j],s.sd/np.sqrt(s.D[j])))
    return med,r,best
def go(i,rs=(1.6,2.1,2.6)):
    l=line(i); D=dips_of(l.e); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); REF=None; from pics import wcs
    for c in l.camps:
        X=[x for x in l.tt if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1]
        if not X: continue
        o=load(l.e,c); roll(o); g=o.g0; t=o.t[g]; mask=near(t,D,.02); px,nb=nbrs(l.e,c,o); w=wcs(o)
        if REF is None: REF=[(n[0],w.all_pix2world([[n[1],n[2]]],0)[0],n[3]) for n in nb if n[3]<o.kp+3]
        cen=R[c]['meta']['cen']; P=[(l.e,cen,o.kp)]+[(a,w.all_world2pix([s],0)[0]+np.array(cen)-px,m) for a,s,m in REF]
        for nme,p,m in P:
            if not(-0.5<p[0]<o.img.shape[1]-.5 and -0.5<p[1]<o.img.shape[0]-.5): continue
            for r in rs:
                ap=aper(o,p[0],p[1],r)
                if ap.sum()<5: continue
                med,v,b=cur(o,g,t,mask,ap,l.dur,D,X); print(f"{i} C{c} aperture on {nme} Kp{m:.1f} r{r} ({int(ap.sum())} px, {med:.3g} e/s): "+' | '.join(f"{x:.2f}: {d*med:.0f}+-{e*med:.0f} e/s = {f0(d)}+-{f0(e)} ppm ({d/e:.1f}s)" for x,(d,e) in zip(X,v)),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: go(int(a))
