# clean every star of a campaign, then weight cadences by the noise shared across the campaign / channel
import sys,os,time,warnings,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2e/code'); import k2pipe as G
W='/home/claude/marion/k2e/data/'; os.makedirs(W+'cl',exist_ok=True); warnings.simplefilter('ignore')
def ensemble(r,w,ch):
    sg=np.where(w>0,1/np.sqrt(np.maximum(w,1e-20)),0); Z=np.where(w>0,r/np.where(sg>0,sg,1),np.nan).astype('f4'); nd=0
    def apply(idx):
        nonlocal nd
        z=Z[idx]; c=np.isfinite(z).sum(0); S=1.4826*np.nanmedian(np.abs(z),0); M=np.nanmedian(z,0); lo=c<12; S[lo]=1; M[lo]=0; S[~np.isfinite(S)]=1; M[~np.isfinite(M)]=0; e=1.25/np.sqrt(np.maximum(c,1))
        S=np.where(S>1+2.2*e,S,1); m2=np.where(np.abs(M)>3*e,(M/0.45)**2,0); f=np.sqrt(S**2*(1+m2)); f=np.where((S>2.5)|(np.abs(M)>1.2),0,f); nd+=int((f!=1).sum()); return f
    F=np.ones_like(sg); f=apply(np.arange(len(r))); F*=f
    for q in np.unique(ch[np.isfinite(ch)]):
        k=np.where(ch==q)[0]
        if len(k)>=15: f2=apply(k); F[k]=np.where((f2==0)|(F[k]==0),0,np.maximum(F[k],f2))
    s2=sg*F; return np.where(s2>0,1/np.maximum(s2,1e-12)**2,0).astype('f4'),nd
def run(c):
    f=W+f'lc/c{c:03d}.npz'; o=W+f'cl/c{c:03d}/'
    if os.path.exists(o+'done') or not os.path.exists(f): return
    os.makedirs(o,exist_ok=True)
    t0=time.time(); z=np.load(f); s=pd.concat([pd.read_parquet(W+x) for x in('sample_k2.parquet',)]).set_index('epic'); ep=z['epic']; m=len(ep); T,E,S=z['T'],z['E'],z['S']; n=T.shape[1]; out={}
    R=s.R.reindex(ep).values; M=s.M.reindex(ep).values; km=np.clip(3*G.T14(40.,G.rho_R1(R,M)),0.5,0.75)
    for nm,A in(('E',E),('S',S)):
        r=np.zeros((m,n),'f4'); w=np.zeros((m,n),'f4'); inf=np.zeros((m,7),'f4')
        for k in range(m):
            y=A[k]; ok=np.isfinite(y)&np.isfinite(T[k])
            if ok.sum()<300: inf[k,6]=-9; continue
            rc,a,b,i=G.clean(np.where(ok,y,0),ok,float(km[k])); inf[k,:6]=i; inf[k,6]=rc
            if rc==0: r[k]=a; w[k]=b
        w2,nd=ensemble(r,w,z['meta'][:,3]); out['r'+nm]=r; out['w'+nm]=w2; out['i'+nm]=inf; print(f'C{c} {nm}: ok {(inf[:,6]==0).sum()}/{m}, noisy cadences {nd}',flush=True)
    out.update(epic=ep,T=T,meta=z['meta']); [np.save(o+k+'.npy',v) for k,v in out.items()]; open(o+'done','w').write('1'); print(f'C{c} cleaned in {time.time()-t0:.0f} s',flush=True)
if __name__=='__main__':
    cs=[int(x) for x in sys.argv[1:]] or [0,1,2,3,4,5,6,7,8,12,13,14,15,16,17,18,19,91,92,102,111,112]
    for c in cs: run(c)
