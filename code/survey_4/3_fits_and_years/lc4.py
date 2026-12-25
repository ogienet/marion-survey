"""Data Release 4: light curves of the stars that K2 watched in several campaigns.
Our own light from the raw pixels, and the published EVEREST and K2SFF light curves, each divided by a running median of the star
over 2.5 days. The dips of all known planets and candidates of the star are left out of the median."""
import sys,os,pickle,numpy as np,pandas as pd; sys.path[:0]=['/home/claude/marion/k2/code','/home/claude/marion/sib']
import k2lc as K
from scipy.ndimage import median_filter
H='/home/claude/marion/sib/'; DK=.0204335981; O=pickle.load(open(H+'fits4.pkl','rb')); BK=2454833.
from duofit import HIT      # exposures that a cosmic ray has spoiled
# star: folder of our own light, campaigns, clocks to leave out (year, time, length in hours); a single dip has the year 1e5
one=lambda t,h:(1e5,t,h)
S={211904757:('vp',(5,16,18),[(75.66586,3301.9653,3.60),(26.67138,3268.6791,1.51)]),
   248604454:('vp',(14,),[(4.140788,3112.5558,1.46),(9.768789,3120.1098,2.56)]),
   206344313:('vp',(3,),[(10.886037,2180.5235,2.49),(2.45779,2179.1507,1.78),(5.2327,2145.9102,2.6)]),
   211711685:('vp_all',(5,16,18),[(49.84319,3270.7716,5.92),one(2312.9862,9.41),one(3294.2982,9.41),(15.4625,2310.87,3.6)]),
   212621588:('vp_duo',(6,17),[one(2411.2896,3.44),one(3371.3829,3.44)]),
   211407372:('vp',(5,18),[(42.58002,2365.2133,2.65)]),
   211970147:('vp',(5,16,18),[(68.68809,3308.5451,2.13),(9.916750,2316.57,3.0)]),
   211514919:('vp',(16,18),[(50.33255,3288.0995,6.09)]),
   212157852:('brlc',(5,16,18),[(91.93062,3330.9348,6.56)]),
   212563850:('vp_duo',(6,17),[one(2459.2415,5.24),one(3395.8397,5.24),(14.3093,2389.77,2.4)]),
   211351097:('vp_duo',(5,18),[one(2328.8361,6.08),one(3442.3064,6.08)])}
def flat(t,y,clocks,win=2.5):
    inn=np.zeros(len(t),bool)
    for P,T0,h in clocks: inn|=np.abs((t-T0+P/2)%P-P/2)<h/48*1.25+.01
    good=np.isfinite(y)&~inn; r=np.full(len(t),np.nan)
    seg=np.concatenate([[0],np.where(np.diff(t)>.6)[0]+1,[len(t)]])      # a gap of more than 14 hours starts a new piece
    for a,b in zip(seg,seg[1:]):
        g=np.where(good[a:b])[0]
        if len(g)<20: continue
        m=median_filter(y[a:b][g],size=min(int(round(win/DK))|1,2*(len(g)//2)-1),mode='nearest'); r[a:b]=y[a:b]/np.interp(np.arange(b-a),g,m)
    return r,inn
def rob(r,inn): v=r[np.isfinite(r)&~inn]-1; return 1.4826*np.median(np.abs(v-np.median(v)))
if __name__=='__main__':
    os.makedirs(H+'lc4',exist_ok=True)
    only=[int(x) for x in sys.argv[1:]]
    for e,(fo,cc,ck) in S.items():
        if only and e not in only: continue
        T=[]
        for c in cc:
            if fo=='brlc': o=np.load(H+f'brlc/{e}_{c}.npz'); t,y=o['t'],1+o['z']; u=o['u']
            else: o=pickle.load(open(H+f'{fo}/{e}_{c}.pkl','rb')); t,y=o['t'],1+o['z']['all'].astype(float); u=o['used']['all']
            i=np.argsort(t); t,y=t[i],y[i]; r,inn=flat(t,y,ck); s=rob(r,inn); d=pd.DataFrame(dict(time_bjd=np.round(t+BK,6),campaign=c,flux=np.round(r,6),error=round(s,6)))
            for nm,fn in (('everest',K.everest),('k2sff',K.k2sff)):
                try: a,*h=fn(e,c)
                except Exception as z: a=None
                if a is None: print(e,c,nm,'none'); continue
                n=a.dtype.names; tt=a['T'].astype('f8') if (nm=='k2sff' and 'T' in n) else a['TIME'].astype('f8'); yy=(a['FCOR'] if 'FCOR' in n else a['FLUX']).astype('f8')
                if nm=='everest' and 'QUALITY' in n: q=a['QUALITY'].astype('i8'); yy=np.where((q&((1<<20)|(1<<15)|(1<<16)))>0,np.nan,yy)
                g=np.isfinite(tt)&np.isfinite(yy); tt,yy=tt[g],yy[g]; i=np.argsort(tt); tt,yy=tt[i],yy[i]; rr,ii=flat(tt,yy/np.median(yy),ck); s2=rob(rr,ii); bad=rr>1+5*s2; rr=np.where(bad,np.nan,rr)
                j=np.clip(np.searchsorted(tt,t),1,len(tt)-1); j=np.where(np.abs(tt[j]-t)<np.abs(tt[j-1]-t),j,j-1); near=np.abs(tt[j]-t)<.008; d['flux_'+nm]=np.round(np.where(near,rr[j],np.nan),6); d['error_'+nm]=round(s2,6)
            T.append(d)
        T=pd.concat(T,ignore_index=True); T=T[np.isfinite(T.flux)]; hi=T.flux>1+6*T.error; T.loc[hi,'flux']=np.nan
        for (e_,c_),L in HIT.items():
            if e_==e:
                for tq in L: T.loc[(T.campaign==c_)&((T.time_bjd-BK-tq).abs()<.006),'flux']=np.nan
        T.to_csv(H+f'lc4/{e}.csv',index=False); print(e,len(T),T.groupby('campaign').agg({c:'count' for c in T if c.startswith('flux')}).to_dict(),'errors ppm',(T.groupby('campaign')[[c for c in T if c.startswith('err')]].first()*1e6).round().astype(int).values.tolist(),flush=True)
