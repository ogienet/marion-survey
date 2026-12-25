# Data Release 4: the dips in campaigns 3 to 8 as they show in K2SC (Aigrain et al. 2016), a version of the light that played no part in the search
import io,os,requests,numpy as np,pickle
from astropy.io import fits as pf
O=pickle.load(open('fits4.pkl','rb')); BK=2454833.
D={211904757:(3.62,[(5,2318.3085)]),211407372:(2.65,[(5,2322.6333),(5,2365.2133)]),211711685:(5.89,[(5,2323.7504),(5,2373.5963)]),-211711685:(9.41,[(5,2312.9862)]),212621588:(3.44,[(6,2411.2896)]),211970147:(2.13,[(5,2346.9120)]),212157852:(6.55,[(5,2319.6976)]),212563850:(5.24,[(6,2459.2415)]),211351097:(6.08,[(5,2328.8361)])}
def get(e,c):
    f=f'k2sc/{e}_{c}.npz'
    if os.path.exists(f): z=np.load(f); return z['t'],z['f'],z['m'],z['tt']
    u=f'https://archive.stsci.edu/hlsps/k2sc/v2/c{c:02d}/{str(e)[:4]}00000/hlsp_k2sc_k2_llc_{e}-c{c:02d}_kepler_v2_lc.fits'; r=requests.get(u,timeout=60)
    if r.status_code!=200: print(e,c,'status',r.status_code); return None
    d=pf.open(io.BytesIO(r.content))[1].data; t,f_,m,tt=np.asarray(d['time'],float),np.asarray(d['flux'],float),np.asarray(d['mflags']).astype(int),np.asarray(d['trtime'],float); np.savez_compressed(f,t=t,f=f_,m=m,tt=tt); return t,f_,m,tt
from scipy.ndimage import median_filter
out=[]
for e,(h,ds) in D.items():
    for c,t0 in ds:
        z=get(abs(e),c)
        if z is None: continue
        t,f,m,tt=z; ok=np.isfinite(t)&np.isfinite(f); t,f,m=t[ok],f[ok],m[ok]; y=f/np.nanmedian(f)
        # slow changes: running median over 2.5 days without the dip
        half=h/48; inn=np.abs(t-t0)<half*1.15; g=~inn; ti=np.arange(len(t)); w=int(round(2.5/0.0204)); yy=np.interp(t,t[g],median_filter(y[g],size=w,mode='nearest')); r=y/yy-1; s=1.4826*np.median(np.abs(r[g]-np.median(r[g]))); good=np.abs(r)<4*s; good|=(r<0)&inn
        def box(tc,hw): a=(np.abs(t-tc)<hw)&good; return (-r[a].mean(),a.sum()) if a.sum()>=max(2,.6*2*hw/.0204) else (np.nan,0)
        d0,n0=box(t0,half*.92); B=np.array([box(x,half*.92)[0] for x in np.arange(t[0]+.5,t[-1]-.5,half) if abs(x-t0)>half*2.5]); sd=1.4826*np.nanmedian(np.abs(B-np.nanmedian(B))); out.append((abs(e),e<0,c,t0,d0*1e6,sd*1e6,d0/sd,n0)); print(abs(e),'long' if e<0 else '',f'C{c} {t0:.2f} depth {d0*1e6:.0f} +- {sd*1e6:.0f} ppm = {d0/sd:.1f} sigma, {n0} points; noise per point {s*1e6:.0f}; stronger boxes elsewhere {int((B>d0).sum())} of {np.isfinite(B).sum()}')

# the star with seven transits in campaign 3: all of them together
import pandas as pd
G=pd.read_csv('/home/claude/marion/final/marion_g_r4.csv'); r_=G[G.id==206344313].iloc[0]; P,T0,h=r_.P,r_['T0']-BK,r_.dur; z=get(206344313,3)
if z is not None:
    t,f,m,tt=z; ok=np.isfinite(t)&np.isfinite(f); t,f=t[ok],f[ok]; y=f/np.nanmedian(f); half=h/48; ph=np.abs((t-T0+P/2)%P-P/2); inn=ph<half*1.15; w=int(round(2.0/0.0204)); r=y/np.interp(t,t[~inn],median_filter(y[~inn],size=w,mode='nearest'))-1; s=1.4826*np.median(np.abs(r[~inn])); good=(np.abs(r)<4*s)|((r<0)&inn)
    def fold(T): a=(np.abs((t-T+P/2)%P-P/2)<half*.92)&good; return -r[a].mean(),len(set(np.round((t[a]-T)/P)))
    d0,nd=fold(T0); B=np.array([fold(T0+x)[0] for x in np.arange(half*2.5,P-half*2.5,half)]); sd=1.4826*np.median(np.abs(B-np.median(B))); out.append((206344313,False,3,T0,d0*1e6,sd*1e6,d0/sd,nd)); print(206344313,f'C3 {nd} dips together: depth {d0*1e6:.0f} +- {sd*1e6:.0f} ppm = {d0/sd:.1f} sigma; stronger at other start times {int((B>d0).sum())} of {len(B)}')
pd.DataFrame(out,columns=['epic','long','campaign','time_bkjd','depth_ppm','err_ppm','sigma','points']).to_csv('k2sc4.csv',index=False)
