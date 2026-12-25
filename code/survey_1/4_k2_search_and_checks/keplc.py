# original Kepler field: all long-cadence quarters of one star, cleaned quarter by quarter
import sys,re,numpy as np,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,k2pipe as G
S='https://stpubdata.s3.amazonaws.com/'
QB=(1|2|4|8|16|32|64|256|1024*2|(1<<15)|(1<<16))
def keys(kic):
    k=f'{int(kic):09d}'; b=K.get(S+f'?list-type=2&prefix=kepler/public/lightcurves/{k[:4]}/{k}/'); 
    return [] if b is None else [x for x in re.findall(r'<Key>([^<]+)</Key>',b.decode()) if x.endswith('_llc.fits')]
def quarter(u):
    a,h0,h1=K.read(S+u,None)
    if a is None: return None
    t=a['TIME'].astype('f8'); f=a['PDCSAP_FLUX'].astype('f8'); q=a['SAP_QUALITY'].astype('i8'); ok=np.isfinite(t)&np.isfinite(f)&((q&QB)==0)
    def g(h,k):
        try: return float(h.get(k,'nan'))
        except Exception: return np.nan
    return dict(t=t,f=f,ok=ok,cad=a['CADENCENO'].astype('i8'),q=q,quarter=g(h0,'QUARTER'),chan=g(h0,'CHANNEL'),crowd=g(h1,'CROWDSAP'),flfr=g(h1,'FLFRCSAP'),kepmag=g(h0,'KEPMAG'))
def star(kic,ex=None):
    k=keys(kic); R=list((ex.map if ex else map)(quarter,k)); return [r for r in R if r is not None]
def prep(Q,R,M,pm=60.):
    km=float(np.clip(3*G.T14(pm,G.rho_R1(R,M)),0.5,0.8)); T=[];F=[];W=[];inf=[]
    for r in Q:
        if r['ok'].sum()<300: continue
        i=r['cad']-r['cad'].min(); n=i.max()+1; t=np.full(n,np.nan);f=np.zeros(n);o=np.zeros(n,bool); t[i]=r['t'];f[i]=np.where(r['ok'],r['f'],0);o[i]=r['ok']; m=np.median(f[o]); 
        if not m>0: continue
        rc,a,w,info=G.clean(f/m-1,o,km); inf.append((r['quarter'],info[0],info[1],info[2],rc))
        if rc==0: T.append(t);F.append(a);W.append(w)
    return T,F,W,inf
