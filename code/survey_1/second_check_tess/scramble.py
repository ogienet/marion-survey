# for short periods a single phase scan holds few independent clocks: give every sector its own random phase (dips do not line up any more), same +-0.03 d freedom
import sys; from loc import *
def go(no,NR=3000,secs=None):
    r,g,P,tz,dur,Ss=prepare(no,secs); st=0.005; k=int(round(0.03/st)); dts=np.arange(-k,k+1)*st; Ss2=[]; D=[];V=[]
    for S in Ss: prep(S,S.best,S.oth)
    c=[clock(Ss,P,tz+d,dur) for d in dts]; z=[x[0]/x[1] for x in c]; i=int(np.argmax(z)); z0=clock(Ss,P,tz,dur); z0=z0[0]/z0[1]
    ph=np.arange(0,P,st); n=len(ph)
    for S in Ss:
        prep(S,S.best,S.own|S.oth); d=np.full(n,np.nan); v=np.full(n,np.nan)
        for j,p in enumerate(ph):
            q=clock([S],P,tz+p,dur)
            if q: d[j],v[j]=q[0],q[1]
        nmax=np.nanmin(v); d[v>1.8*nmax]=np.nan; D.append(d); V.append(1/v**2)
    D=np.array(D); V=np.array(V); rng=np.random.default_rng(2); mx=[]; m0=[]
    while len(mx)<NR:
        b=rng.integers(0,n,len(D)); idx=(b[:,None]+np.arange(-k,k+1)[None])%n; d=np.take_along_axis(D,idx,1); v=np.take_along_axis(V,idx,1); ok=np.isfinite(d); w=np.where(ok,v,0); s=w.sum(0)
        if (ok.mean(0)<0.8).any(): continue
        zz=(w*np.where(ok,d,0)).sum(0)/np.sqrt(s); mx.append(zz.max()); m0.append(zz[k])
    m0=np.array(m0); mx=np.array(mx); sc=np.std(m0); print('L%02d scrambled clocks N=%d: scatter %.2f x white; claimed clock %.1f sigma in these units (best within 0.03 d %.1f at %+.3f); scrambled with the same freedom: 99%% %.1f, max %.1f, >=4 sigma: %d, >= claimed: %d'%(no,NR,sc,z0/sc,z[i]/sc,dts[i],np.percentile(mx,99)/sc,mx.max()/sc,(mx/sc>=4).sum(),(mx>=z[i]).sum()),flush=True)
for a in sys.argv[1].split(','): go(int(a))
