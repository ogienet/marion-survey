"""line 902: mean image of the two halves, column sums, and which columns overflow"""
from twod import *
np.set_printoptions(linewidth=220,suppress=True)
for c in (111,112):
    o=load_tpf(236344753,c); roll_pos(o); G=gaia_px(o,236344753,EPOCH[c]); S=np.where(o.val,o.img,np.nan); print(f'C{c} star {G.px[0]:.3f}/{G.py[0]:.3f}, companion {G.px[1]:.3f}/{G.py[1]:.3f}; overflow columns {satcols(o)}; roll step {np.std(o.s[o.g0]):.2f} px; axis of the roll {o.v[0]}')
    print(np.round(S/1000,1)[::-1]); print('column sums (1000 e/s)',np.round(np.nansum(S,0)/1000,1)); pk=np.nanmax(np.where(o.val,np.nanpercentile(o.f[o.ok],99,axis=0),np.nan),0); print('99% level of the brightest pixel per column',np.round(pk/1000,1))
