# Kepler field: put the cleaned 30-day pieces of all stars into one file per stretch of time, in the format of the TESS search
import sys,os,glob,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/pc'); import mdata as X
I='/home/claude/marion/kep/lc/'; O='/home/claude/marion/kep/pack/'; os.makedirs(O,exist_ok=True); s=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').set_index('kepid'); B={}; t0=time.time(); n=0; no=[]
for f in sorted(glob.glob(I+'p*.pkl')):
    for k,L in pickle.load(open(f,'rb')):
        if isinstance(L,str) or not L: no.append(k); continue
        n+=1
        for c,t,m,a,sg,cr,q,nz,kn,ns in L:
            i=np.zeros(9,'f4'); i[0],i[1],i[2],i[3]=nz,kn,ns,q; i[8]=1/max(cr,.03); B.setdefault(c,[]).append((k,t,0.0204335981,m,a,sg,i))
print(n,'stars',len(no),'without data',len(B),'stretches',round(time.time()-t0),'s',flush=True)
for c in sorted(B):
    R=B[c]; nd=X.save(f'{O}s{c:03d}.npz',c,R,np.zeros(len(R),int),np.array([s.kepmag[r[0]] for r in R]))
    if c%10==0: print(c,len(R),'pieces; steps down-weighted',nd,round(time.time()-t0),'s',flush=True)
print('PACKED',round(sum(os.path.getsize(x) for x in glob.glob(O+'*.npz'))/1e6),'MB')
