"""line 121: the target and its bright neighbour 14.4 arcsec away: own photometry for each, two-star image fit"""
import run_sig as rs
from run_sig import *
from pixels import scene
import place2
e=204366783; r=LIST[LIST.no==121].iloc[0]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; ch=CH[str(e)]['15']; q=own_campaign(e,15,ch); o=q.o; G=gaia_px(o,e,EPOCH[15]); np.set_printoptions(linewidth=200,suppress=True,precision=0)
print('image e/s'); print(np.round(np.where(o.val,o.img,np.nan))); print(G[['sep','phot_g_mean_mag','px','py']].head(5).round(2).to_string())
b=G.iloc[1]; print('neighbour pixel',b.px,b.py,'stamp',o.img.shape)
def curve(ap,lab):
    y=np.nansum(o.g[q.g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; best=None
    for dt in (0.5,0.75,1.0,1.5):
        for win,deg in ((3.0,5),(5.0,4),(8.0,5)):
            A=design(q.t,dt,q.s,q.b,win,deg,[]); g,sg,rs_=robust_fit(y,A,dn=6.); L=mk(q.t,y,A,g,dur,'c15'); m=(L.D>0.6*L.full)&~in_dips(L.tc,[(P,T0,dur)],0.05); d=-(L.N/np.maximum(L.D,1e-9))[m]; sc=1.4826*np.median(np.abs(d-np.median(d)))
            if best is None or sc<best[0]: best=(sc,L,dt,win,deg)
    L=best[1]; s=stats([L],P,T0,dur,600); g=grp(dips([L],P,T0+s['off'],s['rand_std'])); print(f"{lab}: flux {med:.0f} e/s, scatter per dip {f0(best[0])}, depth {f0(s['depth'])}+-{f0(s['err'])} ({s['sig']:.1f}s) lost light {s['depth']*med:.1f}+-{s['err']*med:.1f} e/s; deepest other {f0(s['deepest_other'])} rank {s['rankd']}/{s['n_other']} rand>= {s['rand_ge']}/600 pos {g['npos']}/{g['n']} oe {g['oe']:.1f}; single "+' '.join(f"{f0(x[3])}" for x in dips([L],P,T0+s['off'],s['rand_std'])))
    return L,s
yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]
for rad in (1.3,1.7,2.1,2.6): 
    ap=aperture(o,b.px,b.py,rad); 
    if ap.sum()>=3: curve(ap,f'bright neighbour, r {rad} ({int(ap.sum())} px)')
for rad in (1.0,1.3,1.7,2.1):
    ap=aperture(o,G.px[0],G.py[0],rad); 
    if ap.sum()>=2: curve(ap,f'target, r {rad} ({int(ap.sum())} px)')
curve(o.val.astype(float),'whole stamp')
curve(np.where(o.val&(o.img>150),1.,0.),'all bright pixels')
import json as _j
h=fits.open(B+f'data/sff/{e}-c15.fits'); print({k:h[1].header.get(k) for k in ('MASKTYPE','MASKINDE','NPIXSAP')}); m=h[1].header.get('MASKINDE'); tb='PRF_APER_TBL' if 'PRF' in str(h[1].header['MASKTYPE']) else 'CIRC_APER_TBL'; print(tb); print(h[tb].data[int(m)] if tb in [x.name for x in h] else [x.name for x in h])
