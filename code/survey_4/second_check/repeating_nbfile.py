"""neighbour list per star from the EVEREST headers (EPIC catalogue: pixel place and Kp), written in the format that analyse.gaia_px reads.  No outside catalogue is asked."""
import glob, os, numpy as np, pandas as pd
os.environ.setdefault('K2LIST','list.csv')
from lib import *
import warnings; warnings.filterwarnings('ignore')
for e in LIST.epic.unique():
    fs=sorted(glob.glob(f'{B}data/eve/{e}-c*.fits')); R={}
    for f in fs:
        c=int(f[-7:-5]); h=fits.getheader(f,1); o=load_tpf(e,c); H=o.hdr
        ra0,de0=o.p['RA_OBJ'],o.p['DEC_OBJ']; px0=o.wcs.all_world2pix([[ra0,de0]],0)[0]
        nb=[(h[f'NRBY{i:02d}ID'],h[f'NRBY{i:02d}X']-h[f'NRBY{i:02d}X0'],h[f'NRBY{i:02d}Y']-h[f'NRBY{i:02d}Y0'],h[f'NRBY{i:02d}M']) for i in range(1,60) if f'NRBY{i:02d}ID' in h]
        me=[n for n in nb if n[0]==e]
        x0,y0=(me[0][1],me[0][2]) if me else px0
        for i,x,y,m in nb:
            w=o.wcs.all_pix2world([[px0[0]+x-x0,px0[1]+y-y0]],0)[0]; R.setdefault(i,(i,w[0],w[1],m))
        if e not in R: R[e]=(e,ra0,de0,o.p['KEPMAG'] or 15)
        break
    v=[R[e]]+[R[i] for i in R if i!=e]
    d=pd.DataFrame([dict(source_id=i,ra=(ra0 if i==e else a),dec=(de0 if i==e else b),parallax=np.nan,parallax_error=np.nan,pmra=0.,pmdec=0.,phot_g_mean_mag=(m if m and np.isfinite(m) else 20.),phot_bp_mean_mag=np.nan,phot_rp_mean_mag=np.nan,ruwe=np.nan,radial_velocity=np.nan) for i,a,b,m in v])
    d.to_csv(f'{B}data/gaia/{e}.csv',index=False)
    s=np.hypot((d.ra-ra0)*np.cos(np.radians(de0)),d.dec-de0)*3600
    print(e,' '.join(f'{a:.1f}"({b-d.phot_g_mean_mag[0]:+.1f})' for a,b in zip(s[1:],d.phot_g_mean_mag[1:])))
