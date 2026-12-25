"""is the lost light star-shaped?  loss image against a*S + shift terms: what is left, compared with the same for losses planted at other times; and the loss through apertures of growing size"""
from place import *
def go(i,extra=(),T=None,shift_=0.,rad=3.2):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)+[(x,l.dur,0) for x in extra]; dur=T/24 if T else l.dur
    for x0 in list(l.tt)+list(extra):
        x=x0+shift_/24; c=[c for c in l.camps if R[c]['PLD'].t[0]-1<x<R[c]['PLD'].t[-1]+1][0]; o=load(l.e,c); roll(o); q=R[c]['ROLL']; good=q.good.copy()
        if good.mean()<0.9: good=R[c]['PLD'].good.copy()
        # outliers of the aperture near the listed dip that were clipped as brightenings are kept in the fit of a sudden drop
        w=np.abs(q.t-x)<dur; good|=w&(np.abs(flat_(q))<10*q.sg)
        idx,Y,Rr,Q=pixres(o,q,good); t=q.t[good]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; cx,cy=R[c]['meta']['cen']; rr=np.hypot(xx-cx,yy-cy); im=o.im0; u=(o.val&(rr<rad)).ravel()
        tt=np.arange(t[0]+0.2,t[-1]-0.2,max(dur/2,0.04)); tt=tt[~near(tt,D,dur/2+0.05)]; N,Dn=sums(t,Rr,Q,dur,np.r_[x,tt]); I=-N[0]/Dn[0]; ok=Dn[1:]>0.5*full(dur); NU=(-N[1:][ok]/np.sqrt(Dn[1:][ok])[:,None])/np.sqrt(Dn[0]); V=NU[:,u]; S=im.ravel()[u]; d=.25
        Tm=np.array([S]+[((nshift(im,(b*d,a*d),order=3,mode='nearest')-nshift(im,(-b*d,-a*d),order=3,mode='nearest'))/(2*d)).ravel()[u] for a,b in ((1,0),(0,1))]); C=np.cov(V.T); reg=.02; Ci=np.linalg.inv((1-reg)*C+reg*np.diag(np.diag(C))+np.eye(len(C))*reg*np.median(np.diag(C))); Hi=np.linalg.inv(Tm@Ci@Tm.T)
        def left(v): a=Hi@(Tm@Ci@v); r=v-a@Tm; return float(r@Ci@r),a[0],r
        c0,a0,r0=left(I[u]); cn=np.array([left(v)[0] for v in V]); z=r0/np.sqrt(np.diag(C)); j=np.argsort(-np.abs(z))[:3]; px=np.where(u)[0]
        # a single pixel instead of the star: best one
        best=max(((Ci[k]@I[u])**2/Ci[k,k],k) for k in range(len(S))); gs=(S@Ci@I[u])**2/(S@Ci@S)
        # depth in rings
        s=f"{i} {l.e} C{c} {x:.2f} box {dur*24:.1f} h: star-shaped {f0(a0)} ppm, left over chi2 {c0:.0f} for {u.sum()-3} (other times median {np.median(cn):.0f}, as large in {(cn>=c0).mean():.3f}); chi2 explained by the star {gs:.0f}, by the best single pixel ({px[best[1]]%nx},{px[best[1]]//nx}) {best[0]:.0f}; oddest pixels "+' '.join(f"({px[k]%nx},{px[k]//nx}) {z[k]:+.1f}s" for k in j)+' | radius: '
        for r in (1.5,2.0,2.6,3.3,4.2):
            ap=(o.val&(rr<=r)).ravel(); y=np.nansum(o.g[q.idx][:,ap.reshape(ny,nx)],1); y=y/np.median(y)-1; A=q.A; g,sg,_=clip(y,A,q.pen,q.mask); g=g|(w&good); Qa=bmat(A[g],q.pen); ra=y[g]-Qa@(Qa.T@y[g]); tc=np.r_[x,np.arange(t[0]+.1,t[-1]-.1,.03)]; n_,d_=ses(q.t[g],ra,Qa,dur,tc); zz=-n_/np.sqrt(np.maximum(d_,1e-9)); m=(d_>0.4*full(dur))&~near(tc,D,dur/2+.04); v=zz[m]
            for _ in range(6): sd=np.std(v); v=v[np.abs(v-v.mean())<4*sd]
            s+=f"r{r}: {f0(-n_[0]/d_[0])}+-{f0(np.std(v)/np.sqrt(d_[0]))} "
        print(s,flush=True)
def flat_(q):
    from see import flat; return flat(q)
if __name__=='__main__':
    for a in sys.argv[1:]:
        v=a.split(':')
        try: go(int(v[0]),[float(x) for x in v[1].split(',') if x] if len(v)>1 else (),float(v[2]) if len(v)>2 else None,float(v[3]) if len(v)>3 else 0.)
        except Exception:
            import traceback; traceback.print_exc()
