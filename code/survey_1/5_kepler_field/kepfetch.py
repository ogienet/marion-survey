# Kepler field: all long-cadence quarters of each red dwarf, cleaned, cut into 30-day pieces on the mission clock
import sys,os,time,pickle,numpy as np,pandas as pd,concurrent.futures as cf,threading; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,keplc as KL
O='/home/claude/marion/kep/lc/'; os.makedirs(O,exist_ok=True); DK=0.0204335981; CH=1470
def prep(Q,R,M):
    km=float(np.clip(3.2*G.T14(100.,G.rho_R1(R,M)),0.55,1.2)); out=[]
    for r in Q:
        if r['ok'].sum()<300: continue
        c0=int(r['cad'].min()); i=(r['cad']-c0).astype(int); n=int(i.max())+1; t=np.full(n,np.nan); f=np.zeros(n); o=np.zeros(n,bool); t[i]=r['t']; f[i]=np.where(r['ok'],r['f'],0); o[i]=r['ok']; m=np.median(f[o])
        if not m>0: continue
        rc,a,w,info=G.clean(f/m-1,o,km)
        if rc: continue
        g=np.isfinite(t)&(t>0); cad=c0+np.arange(n)
        if g.sum()<300: continue
        t=np.interp(cad,cad[g],t[g]); sg=np.where(w>0,1/np.sqrt(np.maximum(w,1e-30)),0)
        for k in range(cad[0]//CH,cad[-1]//CH+1):
            u=max(0,k*CH-c0); v=min(n,(k+1)*CH-c0)
            if v-u<48 or (sg[u:v]>0).sum()<40: continue
            j=np.arange(u,v); q=sg[u:v]>0; t0=float(np.median((t[u:v]-j*DK)[q])+u*DK); out.append((k+1,t0,v-u,a[u:v].astype('f4'),sg[u:v].astype('f4'),float(r['crowd']) if r['crowd']==r['crowd'] else 1.,float(r['quarter']),float(info[0]),float(info[1]),float(info[2])))
    return out
if __name__=='__main__':
    p,n=int(sys.argv[1]),int(sys.argv[2]); s=pd.read_parquet('/home/claude/marion/kep/data/stars.parquet').iloc[p::n]; B=100; t0=time.time(); tot=0
    with cf.ThreadPoolExecutor(12) as ex, cf.ThreadPoolExecutor(4) as sx:
        for a in range(0,len(s),B):
            fn=f'{O}p{p}_{a//B:03d}.pkl'
            if os.path.exists(fn): continue
            def one(x):
                try: return int(x.kepid),prep(KL.star(int(x.kepid),ex),float(x.R),float(x.M))
                except Exception as e: return int(x.kepid),repr(e)[:150]
            L=list(sx.map(one,s.iloc[a:a+B].itertuples())); pickle.dump(L,open(fn+'.t','wb')); os.replace(fn+'.t',fn); tot+=len(L); print(p,a//B,tot,'stars',sum(len(x[1])==0 for x in L),'empty',sum(isinstance(x[1],str) for x in L),'errors',round(time.time()-t0),'s',flush=True)
    print('DONE',flush=True)
