import sys, run_sig as rs
from run_sig import *
np.set_printoptions(linewidth=200,suppress=True,precision=0)
for a in sys.argv[1:]:
    e,c=map(int,a.split(':')); o=load_tpf(e,c); G=gaia_px(o,e,EPOCH[c]); w=o.wcs.wcs; print(e,c,'Kp',o.p['KEPMAG']); g=G[(G.sep<24)&(G.phot_g_mean_mag<G.phot_g_mean_mag[0]+4.5)]; print(g[['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','ruwe','px','py']].head(14).round(2).to_string()); print(np.round(np.where(o.val,o.img,np.nan))); print('cen',CH[str(e)][str(c)]['cen'],'r',CH[str(e)][str(c)]['r'])
