import run_sig as rs
from run_sig import *
np.set_printoptions(linewidth=200,suppress=True,precision=0)
for e in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.epic==e][0]
    for c in camps(r):
        o=load_tpf(e,c); G=gaia_px(o,e,EPOCH[c]); sc=scene(o,G,*CH[str(e)][str(c)]['cen']); print(e,c,'Kp',o.p['KEPMAG'],'cen',np.round(CH[str(e)][str(c)]['cen'],2),'target px',round(G.px[0],2),round(G.py[0],2),'shift',np.round(sc['shift'],2),'shape',np.round(sc['shape'],2),'free',sc['free'],'co',np.round(sc['co'],0)); print(G[G.sep<30][['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','parallax_error','pmra','pmdec','ruwe','px','py']].head(8).round(2).to_string()); print(np.round(np.where(o.val,o.img,np.nan)))
