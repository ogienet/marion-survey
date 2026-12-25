"""a longer stretch of the light around a time: raw aperture sum, sky, pointing and flags, 3 points per number.  usage: wide.py no t halfwidth_d"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
no,t0,hw=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); e,c=EP[no]; o=load_tpf(e,c); roll_pos(o); ch=CH[str(e)][str(c)]; ap=aperture(o,*ch['cen'],ch['r']); h=fits.open(f'{B}data/tpf/{e}-c{c:02d}.fits.gz')[1].data; F=np.array(h['FLUX'],float); bk=np.array(h['FLUX_BKG'],float); raw=np.nansum(np.where(ap>0,F,0),axis=(1,2)); sky=np.nanmedian(bk,axis=(1,2)); faint=np.nanmedian(F[:,o.faint],1); fin=np.isfinite(o.t); i=np.where(fin&(np.abs(o.t-t0)<hw))[0]; m=np.nanmedian(raw[o.ok])
C,Q,own=curves(e,c,ts=TIMES[no]); r=clean(Q,[(t0,.35)]); 
print(f'{e} C{c}: time, light in the aperture (ppm from median), sky (e/s per pixel), faint pixels, roll position, corrected light (ppm), flags')
for k in i: j=int(np.argmin(np.abs(Q.t-o.t[k]))); print(f"{o.t[k]:9.3f} {(raw[k]/m-1)*1e6:8.0f} {sky[k]:7.1f} {faint[k]:6.1f} {o.s[k]:6.2f} {o.b[k]:6.2f} {(f'{r[j]*1e6:7.0f}'+('' if Q.good[j] else 'x')) if abs(Q.t[j]-o.t[k])<.004 else '      -':>9s}  {o.q[k]}")
