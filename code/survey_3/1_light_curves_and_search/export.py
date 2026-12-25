# compact files for the search on another machine: int16 flux in steps of a tenth of the noise, one-byte noise code, times = campaign clock + cubic per star
import sys,os,glob,time,numpy as np,pandas as pd,zipfile,io
W='/home/claude/marion/k2t/data/'; O='/mnt/user-data/outputs/marion/k2t/data/'; NMAX=1700
def code(r,w):
    """r,w [n,m] -> int16 flux, step, uint8 noise code (0 = unusable), base noise; noise = base*2**((code-1)/24)"""
    g=w>0; s=np.where(g,1/np.sqrt(np.maximum(w,1e-30)),np.nan).astype('f4'); any_=g.any(1); med=np.where(any_,np.nanmedian(np.where(any_[:,None],s,1),1),1.).astype('f4'); lo=np.where(any_,np.nanmin(np.where(any_[:,None],s,1),1),1.).astype('f4'); st=(med/10).astype('f4'); f=np.clip(np.rint(np.where(g,r,0)/st[:,None]),-32767,32767).astype('i2'); c=np.where(g,np.clip(np.rint(24*np.log2(np.where(g,s,1)/lo[:,None]))+1,1,255),0).astype('u1'); return f,st,c,lo
def times(T):
    n,m=T.shape; cnt=np.isfinite(T).sum(1); j=int(np.argmax(cnt)); i=np.arange(m); g=np.isfinite(T[j]); k=np.where(g)[0]; ref=np.interp(i,k,T[j][g]); 
    # linear extension beyond the ends
    if k[0]>0: ref[:k[0]]=T[j][k[0]]-(k[0]-i[:k[0]])*0.0204335
    if k[-1]<m-1: ref[k[-1]+1:]=T[j][k[-1]]+(i[k[-1]+1:]-k[-1])*0.0204335
    x=2*i/(m-1.)-1; B=np.c_[np.ones(m),x,x*x,x**3]; C=np.zeros((n,4)); worst=0
    for a in range(n):
        g=np.isfinite(T[a])
        if g.sum()<50: continue
        d=T[a][g]-ref[g]; h=np.abs(d-np.median(d))<0.004; c=np.linalg.lstsq(B[g][h],d[h],rcond=None)[0]; C[a]=c; worst=max(worst,np.abs(d[h]-B[g][h]@c).max()*86400)
    return ref,C,worst
if __name__=='__main__':
    os.makedirs(O,exist_ok=True); s=pd.read_parquet(W+'sample_k2.parquet').set_index('epic'); camp=pd.read_parquet(W+'sample_camp.parquet'); want={int(c):set(g.epic) for c,g in camp.groupby('camp')}; tot=0
    for d in sorted(glob.glob(W+'cl/c*')):
        nm=os.path.basename(d); c=int(nm[1:4]); 
        if not os.path.exists(d+'/done'): continue
        ep=np.load(d+'/epic.npy'); keep=np.array([int(e) in want.get(c,()) for e in ep]); idx=np.where(keep)[0]
        if not len(idx): continue
        T=np.load(d+'/T.npy',mmap_mode='r'); 
        for a in range(0,len(idx),NMAX):
            f=O+f'k2_{nm}_{a//NMAX}.npz'; q=idx[a:a+NMAX]
            if os.path.exists(f): tot+=os.path.getsize(f); continue
            t0=time.time(); ref,C,worst=times(np.array(T[q])); out=dict(epic=ep[q].astype('i8'),camp=np.int64(c),tref=ref,tc=C)
            for v in 'ES': r=np.array(np.load(d+f'/r{v}.npy',mmap_mode='r')[q]); w=np.array(np.load(d+f'/w{v}.npy',mmap_mode='r')[q]); out['f'+v],out['s'+v],out['c'+v],out['b'+v]=code(r,w)
            np.savez_compressed(f+'.tmp.npz',**out); os.replace(f+'.tmp.npz',f); z=os.path.getsize(f); tot+=z; print(f'{os.path.basename(f)} {len(q)} stars {z/1e6:.1f} MB, clock error at most {worst:.2f} s, {time.time()-t0:.0f} s',flush=True)
    st=s.reset_index()[['epic','R','M','Teff','Kp','G','MKu','dist','c_ra','c_dec','ra','dec','pmra','pmdec','ruwe']]; cs=camp.groupby('epic').camp.apply(lambda x:'/'.join(str(v) for v in sorted(x))); st['camps']=st.epic.map(cs); st=st[st.camps.notna()]; st.round(6).to_csv(O+'stars.csv',index=False); print('stars',len(st),'total MB',round(tot/1e6,1),flush=True)
