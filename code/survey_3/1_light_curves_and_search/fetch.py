# fetch EVEREST and K2SFF light curves for one campaign and store them as compact cadence-grid arrays
import sys,os,time,numpy as np,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2t/code'); import k2lc as K,pandas as pd
O='/home/claude/marion/k2t/data/lc/'; os.makedirs(O,exist_ok=True)
BAD=(1|2|4|8|16|32|64|256|512|1024|2048|(1<<16)|(1<<20)|(1<<22)|(1<<23))
def ev(e,c):
    a,h0,h1=K.everest(e,c)
    if a is None: return None
    t=a['TIME'].astype('f8'); f=a['FLUX'].astype('f8'); q=a['QUALITY'].astype('i8'); cad=a['CADN'].astype('i8'); ok=np.isfinite(t)&np.isfinite(f)&((q&BAD)==0)
    def g(k):
        for h in(h0,h1):
            if k in h:
                try: return float(h[k])
                except Exception: pass
        return np.nan
    return cad,t,f,ok,q,(g('CHANNEL'),g('KEPMAG'),g('CDPP'),g('CDPPR'))
def sf(e,c):
    a,h0,h1=K.k2sff(e,c)
    if a is None: return None
    t=a['T'].astype('f8'); f=a['FCOR'].astype('f8'); return a['CADENCENO'].astype('i8'),t,f,np.isfinite(t)&np.isfinite(f)&(a['MOVING']<0.5)
def one(a):
    e,c=a
    try:
        x=ev(e,c) if int(c) not in(19,91,92) else None
    except Exception as z: x=None
    try: y=sf(e,c)
    except Exception as z: y=None
    return e,x,y
def run(c,ids,nthr=16):
    t0=time.time(); R=[]
    with cf.ThreadPoolExecutor(nthr) as ex:
        for r in ex.map(one,[(int(e),c) for e in ids],chunksize=1):
            if r[1] is not None or r[2] is not None: R.append(r)
    if not R: print(c,'none',flush=True); return
    lo=[x[0][x[0]>1000].min() for r in R for x in(r[1],r[2]) if x is not None and (x[0]>1000).any()]; hi=[x[0].max() for r in R for x in(r[1],r[2]) if x is not None]
    c0=int(np.percentile(lo,3)); c1=int(np.percentile(hi,97)); n=c1-c0+1; m=len(R)
    if n>6000: print(c,'cadence range too wide',c0,c1,flush=True); return
    def cut(x): g=(x[0]>=c0)&(x[0]<=c1); return tuple(v[g] if isinstance(v,np.ndarray) else v for v in x)
    R=[(e,None if x is None else cut(x),None if y is None else cut(y)) for e,x,y in R]
    T=np.full((m,n),np.nan); E=np.full((m,n),np.nan,'f4'); S=np.full((m,n),np.nan,'f4'); me=np.full((m,8),np.nan)
    for k,(e,x,y) in enumerate(R):
        me[k,0]=e
        if y is not None:
            i=y[0]-c0; T[k,i]=y[1]; g=y[3]; md=np.median(y[2][g]) if g.any() else np.nan; f=np.where(g,y[2]/md-1,np.nan); S[k,i]=f; me[k,2]=md
        if x is not None:
            i=x[0]-c0; v=np.isfinite(x[1])&(x[1]>0); T[k,i[v]]=x[1][v]; g=x[3]; md=np.median(x[2][g]) if g.any() else np.nan; f=np.where(g,x[2]/md-1,np.nan); E[k,i]=f; me[k,1]=md; me[k,3:7]=x[5]
    T[T<=0]=np.nan
    np.savez(O+f'c{int(c):03d}.npz',epic=me[:,0].astype('i8'),meta=me.astype('f8'),cad0=c0,T=T,E=E,S=S)
    print(f'C{c}: {m}/{len(ids)} stars, EV {np.isfinite(me[:,1]).sum()}, SF {np.isfinite(me[:,2]).sum()}, {n} cadences, {time.time()-t0:.0f} s',flush=True)
if __name__=='__main__':
    s=pd.read_parquet('/home/claude/marion/k2t/data/sample_camp.parquet'); want=sys.argv[1:] or [str(c) for c in sorted(s.camp.unique())]
    for c in want:
        if os.path.exists(O+f'c{int(c):03d}.npz'): continue
        run(int(c),s[s.camp==int(c)].epic.values)
