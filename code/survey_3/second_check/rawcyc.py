"""raw aperture light in a dip against the light at the same roll position in the neighbouring thruster cycles (no model at all): for every point the median of raw light at roll position +-0.06 px within +-1.5 d, outside the dip.  usage: rawcyc.py no dip radius ..."""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
no=int(sys.argv[1]); radii=[float(x) for x in sys.argv[2:]] or [2.1,3.2]; e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); o=load_tpf(e,c); roll_pos(o); ch=CH[str(e)][str(c)]; g=o.g0; t=o.t[g]; s=o.s[g]; b=o.b[g]
for rad in radii:
    ap=aperture(o,*ch['cen'],rad); y=np.nansum(o.g[g]*ap,axis=(1,2)); y=y/np.median(y)-1
    for i,d in enumerate(R['dips']):
        tc=d[2]; T=max(R['H'],d[1])/24; ind=np.abs(t-tc)<T/2; near=(np.abs(t-tc)<1.6)&(np.abs(t-tc)>T/2+.04); v=[];w=[]
        # local model: line in time + smooth function of roll (median in bins, leave the point's own neighbours out)
        def res(k):
            m=near&(np.abs(s-s[k])<.08)&(np.abs(t-t[k])>.03)&(np.abs(t-t[k])<1.6)
            if m.sum()<6: return np.nan
            p=np.polyfit(t[m]-t[k],y[m],1); r=y[m]-np.polyval(p,t[m]-t[k]); q=np.abs(r-np.median(r))<4*1.48*np.median(np.abs(r-np.median(r)))+1e-9; p=np.polyfit(t[m][q]-t[k],y[m][q],1); return y[k]-p[1]
        ri=np.array([res(k) for k in np.where(ind)[0]]); ro=np.array([res(k) for k in np.where(near)[0]]); n=np.isfinite(ri).sum(); sg=1.4826*np.nanmedian(np.abs(ro-np.nanmedian(ro))); 
        # noise of a mean over n consecutive points
        z=pd.Series(ro).rolling(max(2,int(n)),min_periods=max(1,int(n)//2)).mean().values; print(f"#{no} dip {i+1} radius {rad}: points {n}, mean light against the neighbouring cycles {np.nanmean(ri)*1e6:.0f} ppm, median {np.nanmedian(ri)*1e6:.0f}; scatter of such means nearby {np.nanstd(z)*1e6:.0f}, point scatter {sg*1e6:.0f}; single points "+' '.join('-' if not np.isfinite(x) else f'{x*1e6:.0f}' for x in ri))
