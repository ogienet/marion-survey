"""line 420: campaign 0 before fine pointing (t < 1936) is left out by the quality flags.  What is there, and does the claimed clock (1895.82, 1914.49, 1933.16) show dips in it?"""
import run_sig as rs
from run_sig import *
e=202067585
h=fits.open(f'{B}data/tpf/{e}-c00.fits.gz'); d=h[1].data; t=np.array(d['TIME'],float); q=np.array(d['QUALITY'],int); f=np.array(d['FLUX'],float); p1=np.array(d['POS_CORR1'],float); p2=np.array(d['POS_CORR2'],float)
fin=np.isfinite(t); print('time range',t[fin][0],t[fin][-1],'n',fin.sum());
from collections import Counter
for a,b in ((1880,1915),(1915,1936),(1936,1973)):
    m=fin&(t>=a)&(t<b); print(a,b,'cadences',m.sum(),'flags',Counter(q[m]).most_common(8),'finite flux',int(np.isfinite(f[m]).any((1,2)).sum()))
o=load_tpf(e,0); G=gaia_px(o,e,EPOCH[0]); print(G[['sep','phot_g_mean_mag','px','py']].head(8).round(2).to_string())
hard=1|2|4|8|16|32|64|256|16384|65536|1048576|524288
for nm,ban in (('all but fine-point flag',hard),('only no-data flags',2|65536|32)):
    g=fin&((q&ban)==0)&np.isfinite(f).any((1,2)); m=g&(t<1936); print(nm,'usable before 1936:',m.sum())
    if m.sum()<200: continue
    yy,xx=np.mgrid[0:f.shape[1],0:f.shape[2]]; idx=np.where(m)[0]; X0,Y0=G.px[0],G.py[0]; F=np.nan_to_num(f[idx]); med=np.nanmedian(f[idx],0); bk=np.nanmedian(np.where(med<=np.nanpercentile(med,30),f[idx],np.nan),axis=(1,2)); F=F-bk[:,None,None]
    # follow the star: flux centroid within 3 px of the last position
    cx,cy=X0,Y0; C=[]
    for k in range(len(idx)):
        for _ in range(4):
            w=np.where((xx-cx)**2+(yy-cy)**2<=2.5**2,np.clip(F[k],0,None),0); s=w.sum(); cx,cy=(w*xx).sum()/s,(w*yy).sum()/s
        if np.hypot(cx-X0,cy-Y0)>6: cx,cy=X0,Y0
        C.append((cx,cy))
    C=np.array(C); print('   star position range x %.2f..%.2f y %.2f..%.2f, step rms %.3f px'%(C[:,0].min(),C[:,0].max(),C[:,1].min(),C[:,1].max(),np.hypot(*np.diff(C,axis=0).T).std()))
    for ra in (2.5,3.5,4.5):
        y=np.array([F[k][(xx-C[k,0])**2+(yy-C[k,1])**2<=ra*ra].sum() for k in range(len(idx))]); tt=t[idx]; y=y/np.median(y)-1
        u,s_,v=np.linalg.svd(C-np.median(C,0),full_matrices=False); a=(C-np.median(C,0))@v[0]; b=(C-np.median(C,0))@v[1]
        A=design(tt,1.0,a,b,5.0,4); ok,sg,rr=robust_fit(y,A,dn=6.0); 
        for r in [x for x in LIST.itertuples() if x.epic==e]:
            P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; L=mk(tt,y,A,ok,dur,'c0a'); N=nullscan([L],P,T0,dur); d0=N['d0'][np.isfinite(N['d0'])]; ev=dips([L],P,T0,1.0)
            print(f"   #{r.no} radius {ra}: point scatter {sg*1e6:.0f} ppm, claimed clock {f0(N['claim'][0])}+-{f0(np.std(d0))} n {N['claim'][2]} deepest other {f0(np.nanmax(N['dr'][N['zr']>-50]))} | single "+' '.join(f"{x[2]:.2f}:{x[3]*1e6:.0f}+-{x[4]*1e6:.0f}(cover {x[5]:.2f})" for x in ev))
