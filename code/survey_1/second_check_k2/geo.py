import run_sig as rs
from run_sig import *
o=load_tpf(247094147,13); G=gaia_px(o,247094147,EPOCH[13]); np.set_printoptions(linewidth=200,suppress=True,precision=0)
print(G[['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','px','py','parallax']].to_string()); print(np.round(np.where(o.val,o.img,np.nan)))
ap=CH['247094147']['13']; print(ap); print(aperture(o,*ap['cen'],ap['r']))
import astropy.io.fits as fits
h=fits.open(B+'data/sff/247094147-c13.fits'); print(h[0].header.get('OBJECT'), [ (k,h[1].header.get(k)) for k in ('MASKTYPE','MASKINDE','NPIXSAP')]); m=h[1].header.get('MASKINDE'); tb='PRF_APER_TBL' if 'PRF' in h[1].header['MASKTYPE'] else 'CIRC_APER_TBL'; print(tb,m); print(h[tb].data[int(m)])
