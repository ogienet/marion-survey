"""rotation signals of every star, blind to the claims: light after a 6-day trend and the roll model; Lomb-Scargle peaks"""
from analyse import *
from astropy.timeseries import LombScargle
import json
want=[int(x) for x in sys.argv[1:]] or [int(x) for x in LIST.epic.unique()]
out={}
for e in want:
    rows=LIST[LIST.epic==e]; cs=camps(rows.iloc[0]); out[e]={}
    for c in cs:
        o=load_tpf(int(e),c); roll_pos(o); g=o.g0; G=gaia_px(o,e,EPOCH[c]); cx,cy=G.px[0],G.py[0]; sep0=G.sep0[0]
        yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; im=np.where(o.val,o.img,0); px,py=cx,cy
        for _ in range(3):
            w=np.where((xx-cx)**2+(yy-cy)**2<=4,np.clip(im,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
        A=aperture(o,cx,cy,2.0); y=np.nansum(o.g[g]*A,axis=(1,2)); fl=np.median(y); y=y/fl-1; t=o.t[g]
        M=design(t,6.0,o.s[g],o.b[g],5.0,4); gd,sg,r=robust_fit(y,M,up=8,dn=20); r=r[gd]; tt=t[gd]
        f=np.arange(1/20.,12,0.002); p=LombScargle(tt,r).power(f); i=[]; pp=p.copy()
        for _ in range(5):
            j=pp.argmax(); i.append((float(1/f[j]),float(pp[j]))); pp[np.abs(f-f[j])<0.06]=0
        out[e][c]=i; nb=G[(G.sep<25)&(G.sep>0)&(G.phot_g_mean_mag<G.phot_g_mean_mag[0]+4)]
        print(e,c,'Kp %s G %.2f'%(o.p['KEPMAG'],G.phot_g_mean_mag[0]),'ruwe %.2f plx %.1f'%(G.ruwe[0],G.parallax[0]),'shape',o.img.shape,'nok',int(o.ok.sum()),'t %.2f-%.2f'%(t[0],t[-1]),'flux %.0f'%fl,'cen-gaia %+.2f %+.2f'%(cx-px,cy-py),'roll %.2f'%np.diff(np.percentile(o.s[g],[1,99]))[0],'rms %.0f sg %.0f'%(np.std(r)*1e6,sg*1e6),'LS:',' '.join(f'{a:.3f}d({b:.2f})' for a,b in i),'| nb<25":',' '.join(f'{a:.1f}"({b-G.phot_g_mean_mag[0]:+.1f})' for a,b in zip(nb.sep[:6],nb.phot_g_mean_mag[:6])),len(nb),flush=True)
json.dump(out,open(B+'out/rot_%s.json'%want[0]+'','w'))
