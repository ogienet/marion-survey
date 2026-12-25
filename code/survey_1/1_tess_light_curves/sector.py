# process one TESS sector for every star in the sample: fetch, clean, weight by the noise shared across the detector, save
import sys, time, numpy as np, os, concurrent.futures as cf
sys.path.insert(0,'/home/claude/marion/code'); import lc
W='/home/claude/marion/'
def run(s,ids,kmin,out,nthr=24):
    t0=time.time(); R=[]
    with cf.ThreadPoolExecutor(nthr) as ex:
        for tid,r in ex.map(lc.one,[(int(t),s,float(k)) for t,k in zip(ids,kmin)],chunksize=1):
            if r is not None: R.append((tid,)+r)
    if not R: print(s,'nothing'); return
    tid=np.array([r[0] for r in R]); T0=np.array([r[1] for r in R]); dt=np.array([r[2] for r in R]); n=np.array([r[3] for r in R]); cc=np.array([r[7]['cam']*10+r[7]['ccd'] for r in R]); 
    sig=[np.where(r[5]>0,1/np.sqrt(np.maximum(r[5],1e-12)),0).astype('f4') for r in R]; res=[r[4] for r in R]; nd=0
    for c in np.unique(cc):
        k=np.where(cc==c)[0]
        if len(k)<14: continue
        d=dt[k[0]]; tr=T0[k].min(); of=np.rint((T0[k]-tr)/d).astype(int); N=(of+n[k]).max(); Z=np.full((len(k),N),np.nan,'f4')
        for a,i in enumerate(k):
            g=sig[i]>0; z=np.full(n[i],np.nan,'f4'); z[g]=res[i][g]/sig[i][g]; Z[a,of[a]:of[a]+n[i]]=z
        cnt=np.isfinite(Z).sum(0); 
        with np.errstate(all='ignore'):
            import warnings; warnings.simplefilter('ignore'); S=1.4826*np.nanmedian(np.abs(Z),0); M=np.nanmedian(Z,0)
        S=np.where(cnt>=12,S,1.0); M=np.where(cnt>=12,M,0.0); S[~np.isfinite(S)]=1; M[~np.isfinite(M)]=0; e=1.25/np.sqrt(np.maximum(cnt,1)); S=np.where(S>1+2.2*e,S,1); m2=np.where(np.abs(M)>3*e,(M/0.45)**2,0); fac=np.sqrt(S**2*(1+m2)); fac=np.where((S>2.5)|(np.abs(M)>1.2),0,fac); nd+=int((fac!=1).sum())
        for a,i in enumerate(k): sig[i]=sig[i]*fac[of[a]:of[a]+n[i]].astype('f4')
    off=np.concatenate([[0],np.cumsum(n)]); r=np.concatenate(res); q=np.concatenate(sig); r=np.where(q>0,r,0)
    np.savez(out+f's{s:03d}_meta.npz',tid=tid,t0=T0,dt=dt,n=n,off=off,cc=cc,crowd=np.array([r_[7]['crowd'] for r_ in R]),tmag=np.array([r_[7]['tmag'] for r_ in R]),info=np.array([r_[6] for r_ in R]))
    np.save(out+f's{s:03d}_res.npy',np.clip(np.rint(r/2e-5),-32767,32767).astype('i2')); np.save(out+f's{s:03d}_sig.npy',q.astype('f2'))
    print(f'sector {s}: {len(R)}/{len(ids)} stars, {time.time()-t0:.0f} s, noisy steps down-weighted {nd}',flush=True)
if __name__=='__main__':
    samp=np.load(sys.argv[1]); out=sys.argv[2]; os.makedirs(out,exist_ok=True); part,np_=int(sys.argv[3]),int(sys.argv[4]); z=np.load(W+'tl_ids.npz'); ss=[int(k[1:]) for k in z.files]; ss=sorted(ss,reverse=True)[part::np_]
    ids=samp['tid']; km=samp['kmin']; o=np.argsort(ids); ids=ids[o]; km=km[o]
    for s in ss:
        if os.path.exists(out+f's{s:03d}_sig.npy'): continue
        v=z[f's{s}']; m=np.isin(ids,v,assume_unique=True)
        if m.sum(): run(s,ids[m],km[m],out)
