"""a fifth own light curve: pixels weighted so that the star's own image stands out best against the pixel noise of single events at other times (weights from the other half of the data, 2-day blocks, so that noise is never judged with weights trained on itself).
Used to check the lines whose difference image shows more loss than the aperture light."""
from vl import *
import json, cen
from cen import cum, evs, cinv
from analyse import scene, gaia_px, EPOCH, load_tpf, roll_pos
from ev import nulls
def series(S,r,R,rad=3.6,reg=.003):
    e=int(r.epic); rows=lines(e); sigs=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in rows]; ex=extra(e); P,T0,dur=R['P'],R['T'],R['dur']; cut=R['cut']; CH=json.load(open(f'{B}out/choice_{e}.json'))[str(e)]; out=[]
    for c in S.cs:
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); q=S.CV[c]['ROLL']; sc=scene(o,G,*CH[str(c)]['cen']); g,_,_=regood(q,sigs)
        if len(cut): g=g&~in_dips(q.t,cut,.03)
        Q=orth(q.A[g]); t=q.t[g]; idx=np.where(o.g0)[0][g]; ny,nx=o.img.shape; yy,xx=np.mgrid[0:ny,0:nx]; x0,y0=sc['x0'],sc['y0']; rr=np.hypot(xx-x0,yy-y0); use=(o.val&(rr<rad)).ravel(); Y=np.nan_to_num(o.g[idx].reshape(len(idx),-1)[:,use]); Rr=Y-Q@(Q.T@Y)
        sg=1.4826*np.median(np.abs(Rr),0)+1e-9; ww=np.sqrt(np.mean(np.clip(np.abs(Rr)/sg,0,50)**2,1)); bad=ww>8; Rr[bad]*=(8/ww[bad])[:,None]; E=cum(t,Rr,Q); fl=full(dur); ps=sc['psf']; med=np.where(o.val,o.img,0); nb=np.zeros((ny,nx)); fr=sc['free']; F0=sc['co'][0]
        for j in range(1,len(G)):
            X=G.px[j]+sc['shift'][0]; YY=G.py[j]+sc['shift'][1]
            if -3<X<nx+3 and -3<YY<ny+3:
                a=sc['co'][fr.index(j)] if j in fr else sc['Fg'][j]*max(F0,0)
                if a>0: nb+=a*ps(X,YY)
        s=np.where(rr<4.2,med-nb-sc['co'][-1],0).ravel()[use]
        tt=np.arange(t[0]+.15,t[-1]-.15,max(dur/2,CAD)); tt=tt[~in_dips(tt,sigs+ex,dur/2+.04)]; N1,D1=evs(E,tt,dur); k1=D1>.5*fl; Z=-N1[k1]/np.sqrt(D1[k1])[:,None]; blk=np.floor(tt[k1]/2.).astype(int)%2; W=[]
        for p in (0,1): Ci=cinv(np.cov(Z[blk!=p].T),reg); W.append(Ci@s/(s@Ci@s))
        tc=np.arange(t[0]-.05,t[-1]+.05,.01); N,D=[],[]
        for a in range(0,len(tc),3000): n_,d_=evs(E,tc[a:a+3000],dur); b=np.floor(tc[a:a+3000]/2.).astype(int)%2; N.append(np.where(b==0,n_@W[0],n_@W[1])); D.append(d_)
        l=SE(); l.c=c; l.name='WPIX'; l.dur=dur; l.step=.01; l.tc=tc; l.N=np.concatenate(N); l.D=np.concatenate(D); l.full=fl; z=-l.N/np.sqrt(np.maximum(l.D,1e-12)); l.ok=l.D>.35*fl; m=l.ok&~in_dips(tc,sigs+ex+list(cut),.04+dur/2); v=z[m]
        for _ in range(8): sd=np.std(v); v=v[np.abs(v-v.mean())<4*sd]
        l.sd=float(np.std(v)); l.z=np.where(l.ok,z/l.sd,0); out.append(l)
    return out
if __name__=='__main__':
    for no in [int(x) for x in sys.argv[1:]]:
        r=[x for x in LIST.itertuples() if x.no==no][0]; S=Star(int(r.epic)); R=pickle.load(open(f'{B}out/ev{no}.pkl','rb')); L=series(S,r,R); P,T0,dur=R['P'],R['T'],R['dur']; d,er,n=clocks(packl(L),[P],[T0]); nd,nz,_=nulls(L,P,T0,dur,int(n[0]),1500); s=max(np.std(nd),er[0]); ev=dipsat(L,P,T0); infl=s/er[0]; x=np.array([a[3] for a in ev]); u=np.array([a[4] for a in ev])*infl; g=np.isfinite(x); jb=int(np.nanargmax(np.where(g,x/u,-99))); gg=g.copy(); gg[jb]=False; wo=wm(x[gg],u[gg])
        pickle.dump(dict(d=float(d[0]),err=float(s),n=int(n[0]),nge=int((nz>=d[0]/er[0]).sum()),nn=len(nz),wo=wo,ev=ev,infl=float(infl)),open(f'{B}out/wpix{no}.pkl','wb'))
        print(f"#{no} {r.epic} pixel-weighted own curve: {f0(d[0])}+-{f0(s)} = {d[0]/s:.1f}s, {int((nz>=d[0]/er[0]).sum())}/{len(nz)} wrong clocks as strong (best {nz.max():.1f}, listed {d[0]/er[0]:.1f}); without best dip {f0(wo[0])}+-{f0(wo[1])} ({wo[0]/wo[1]:.1f}s) | "+(' '.join(f"[{a[0]} {a[2]:.2f}: {f0(a[3])}+-{f0(a[4]*infl)}]" for a in ev) if len(ev)<9 else f"{int((x[g]>0).sum())}/{int(g.sum())} positive"),flush=True)
