"""line 903: the 10% drop at 2857.46: every point, light per column, total light in the whole stamp, position; K2SFF raw and EVEREST raw"""
from twod import *
e,c=234541521,112; o=load_tpf(e,c); roll_pos(o); h=fits.open(f'{B}data/tpf/{e}-c{c:02d}.fits.gz')[1].data; F=np.array(h['FLUX'],float); q=np.array(h['QUALITY'],int); t=np.array(h['TIME'],float); G=gaia_px(o,e,EPOCH[c])
C_=np.nansum(F,1); m=o.ok&(t>2855)&(t<2857.2); med=np.nanmedian(C_[m],0); med_all=np.nansum(med); f=fits.open(f'{B}data/eve/{e}-c112.fits')[1].data; te=np.array(f['TIME'],float); fr=np.array(f['FRAW'],float); fr=fr/np.nanmedian(fr)-1; ts_,ys,arc,raw=sff(e,c,1); raw=raw/np.nanmedian(raw)-1
print('star at column %.2f, row %.2f; columns 2..12, change against the 2 d before in ppm of the whole light'%(G.px[0],G.py[0])); print('   time     whole stamp | '+' '.join(f'col{j:2d}  ' for j in range(2,13))+'| EVEREST raw, K2SFF raw, roll s, b, pc1, pc2, flag')
yy,xx=np.mgrid[0:F.shape[1],0:F.shape[2]]
for k in np.where(np.isfinite(t)&(t>2857.10)&(t<2857.80))[0]:
    j=int(np.nanargmin(np.abs(te-t[k]))); i=int(np.argmin(np.abs(ts_-t[k])))
    print(f"{t[k]:9.4f} {(np.nansum(C_[k])/med_all-1)*1e6:10.0f} | "+' '.join(f'{(C_[k,a]-med[a])/med_all*1e6:7.0f}' for a in range(2,13))+f" | {fr[j]*1e6:8.0f} {raw[i]*1e6 if abs(ts_[i]-t[k])<.004 else np.nan:8.0f} {o.s[k]:6.2f} {o.b[k]:6.2f} {o.pc1[k]:6.2f} {o.pc2[k]:6.2f} {q[k]}")
