# Kepler-field red dwarfs: fetch all long-cadence quarters, clean quarter by quarter, write compact files for the search
import sys,os,time,glob,numpy as np,pandas as pd,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,keplc as KL
from export import code
W='/home/claude/marion/k2/data/'; O='/mnt/user-data/outputs/marion/k2/data/'; KW=2*np.pi/372.53; NF=300
def refclock(ex):
    Q=KL.star(8561063,ex); c=np.concatenate([q['cad'] for q in Q]); t=np.concatenate([q['t'] for q in Q]); g=np.isfinite(t)&(t>0); o=np.argsort(c[g]); c,t=c[g][o],t[g][o]; n=int(c.max())+200; i=np.arange(n); k=np.interp(i,c,t); k[i<c[0]]=t[0]-(c[0]-i[i<c[0]])*0.0204335; k[i>c[-1]]=t[-1]+(i[i>c[-1]]-c[-1])*0.0204335; return k
def prep(Q,R,M,kref):
    km=float(np.clip(3*G.T14(60.,G.rho_R1(R,M)),0.5,0.8)); C=[];T=[];F=[];V=[]
    for r in Q:
        if r['ok'].sum()<300: continue
        c0=int(r['cad'].min()); i=(r['cad']-c0).astype(int); n=i.max()+1; t=np.full(n,np.nan);f=np.zeros(n);o=np.zeros(n,bool); t[i]=r['t'];f[i]=np.where(r['ok'],r['f'],0);o[i]=r['ok']; m=np.median(f[o])
        if not m>0: continue
        rc,a,w,info=G.clean(f/m-1,o,km)
        if rc: continue
        g=(w>0)&np.isfinite(t); C.append(c0+np.where(g)[0]);T.append(t[g]);F.append(a[g]);V.append(w[g])
    if not C: return None
    C,T,F,V=[np.concatenate(x) for x in(C,T,F,V)]; o=np.argsort(C); C,T,F,V=C[o],T[o],F[o],V[o]; g=C<len(kref); C,T,F,V=C[g],T[g],F[g],V[g]; t0=kref[C]; p=KW*t0; B=np.c_[np.ones(len(C)),np.cos(p),np.sin(p),np.cos(2*p),np.sin(2*p)]; c=np.linalg.lstsq(B,T-t0,rcond=None)[0]; return C,F,V,c,float(np.abs(T-t0-B@c).max()*86400)
if __name__=='__main__':
    s=pd.read_parquet(W+'sample_kep.parquet'); s=s.sort_values('R'); ids=[int(x) for x in s.epic]; S=s.set_index('epic'); os.makedirs(O,exist_ok=True); s[['epic','R','M','Teff','Kp','G','MKu','dist','c_ra','c_dec','ra','dec','pmra','pmdec','ruwe']].round(6).to_csv(O+'stars_kep.csv',index=False)
    with cf.ThreadPoolExecutor(12) as ex:
        f0=W+'kref.npy'; kref=np.load(f0) if os.path.exists(f0) else refclock(ex); np.save(f0,kref)
        for a in range(0,len(ids),NF):
            fn=O+f'kep_{a//NF:02d}.npz'
            if os.path.exists(fn): continue
            t0=time.time(); D=dict(epic=[],off=[0],dcad=[],f=[],s=[],c=[],b=[],tc=[]); worst=0; nf=0
            for e in ids[a:a+NF]:
                try: x=prep(KL.star(e,ex),float(S.R[e]),float(S.M[e]),kref)
                except Exception as z: print(e,type(z).__name__,z,flush=True); x=None
                if x is None or len(x[0])<1500: nf+=1; continue
                C,F,V,c,wr=x; worst=max(worst,wr); f,st,cd,lo=code(F[None],V[None]); D['epic'].append(e); D['off'].append(D['off'][-1]+len(C)); D['dcad'].append(np.diff(C,prepend=0).astype('u4')); D['f'].append(f[0]);D['s'].append(st[0]);D['c'].append(cd[0]);D['b'].append(lo[0]);D['tc'].append(c)
            np.savez_compressed(fn+'.tmp.npz',epic=np.array(D['epic'],'i8'),off=np.array(D['off'],'i8'),dcad=np.concatenate(D['dcad']),f=np.concatenate(D['f']),s=np.array(D['s'],'f4'),c=np.concatenate(D['c']),b=np.array(D['b'],'f4'),tc=np.array(D['tc']),kref=kref,kw=np.float64(KW)); os.replace(fn+'.tmp.npz',fn); print(f"{os.path.basename(fn)} {len(D['epic'])} stars, {nf} without data, {os.path.getsize(fn)/1e6:.1f} MB, clock error at most {worst:.2f} s, {time.time()-t0:.0f} s",flush=True)
    print('KEPDONE',flush=True)
