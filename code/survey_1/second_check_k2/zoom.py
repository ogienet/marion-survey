import run_sig as rs
from run_sig import *
def zoom(e,c,t0,w=0.35):
    ch=CH[str(e)][str(c)]; q=own_campaign(e,c,ch); o=q.o
    y=np.nansum(np.where(np.isfinite(o.f),o.g,0)*q.ap,axis=(1,2))/q.med
    k=np.interp(o.t,q.t,q.res); 
    print(f'{e} c{c} around {t0}: t, quality, flux/median, residual(ppm), good, roll s')
    m=np.where(np.abs(o.t-t0)<w)[0]
    for i in m:
        j=np.where(q.t==o.t[i])[0]; r=q.res[j[0]]*1e6 if len(j) else np.nan; g=q.good[j[0]] if len(j) else None
        print(f'{o.t[i]:.3f} {(o.t[i]-t0)*24:+5.1f}h q={o.q[i]:7d} {y[i]:.4f} {r:8.0f} {g} s={o.s[i]:+.2f}')
if __name__=='__main__':
    zoom(212194970,16,3265.219)
    o=load_tpf(248818307,14); np.set_printoptions(linewidth=200,precision=0,suppress=True); print(np.round(np.where(o.val,o.img,np.nan))); 
    G=gaia_px(o,248818307,EPOCH[14]); print(G[['sep','phot_g_mean_mag','phot_rp_mean_mag','px','py','parallax']].to_string())
    print('SFF events near 3265'); t,y,a,r=sff(212194970,16); m=np.abs(t-3265.219)<0.3; print(np.c_[t[m],y[m],r[m]])
