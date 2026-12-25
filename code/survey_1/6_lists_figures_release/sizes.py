# final width of a TESS planet: the fitted width, scaled to the mean of the three depth measurements (search light curve, second light curve from raw pixels, independent checker)
import numpy as np,pandas as pd
V=pd.read_csv('/home/claude/skeptic/tess/verdicts.csv')
def width(r):
    """r: a row of tess_table.csv -> width, +error, -error, the ratios used"""
    v=V[(V.tic==r.tic)&((V.period_d/r.P-1).abs()<2e-3)]; q=[1.]
    if r.own_ppm==r.own_ppm and r.own_ppm>0: q.append(r.own_ppm/r.depth_ppm)
    if len(v) and v.iloc[-1].depth_ppm>0: q.append(v.iloc[-1].depth_ppm/r.depth_ppm)
    m=np.mean(q); s=(np.std(q,ddof=1)/np.sqrt(len(q))/m/2) if len(q)>1 else 0.; R=r.Rp*np.sqrt(m); return R,R*np.hypot(r.eRp_up/r.Rp,s),R*np.hypot(r.eRp_lo/r.Rp,s),q
