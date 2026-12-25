from analyse import *
from astropy.timeseries import LombScargle
want=[int(x) for x in sys.argv[1:]]
fig,ax=plt.subplots(len(want),1,figsize=(16,2*len(want))); n=0
for e in want:
    rows=LIST[LIST.epic==e]; cs=camps(rows.iloc[0])
    for c in cs:
        o=load_tpf(int(e),c); roll_pos(o); g=o.g0; ra,dec=o.p['RA_OBJ'],o.p['DEC_OBJ']; cx,cy=o.wcs.all_world2pix([[ra,dec]],0)[0]
        yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; im=np.where(o.val,o.img,0)
        for _ in range(3):
            w=np.where((xx-cx)**2+(yy-cy)**2<=4,np.clip(im,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
        A=aperture(o,cx,cy,2.0); y=np.nansum(o.g[g]*A,axis=(1,2)); fl=np.median(y); y=y/fl-1; t=o.t[g]
        M=design(t,6.0,o.s[g],o.b[g],5.0,4); gd,sg,r=robust_fit(y,M,up=8,dn=20); r=r[gd]; tt=t[gd]
        f=np.arange(1/20.,12,0.002); p=LombScargle(tt,r).power(f); i=[]; pp=p.copy()
        for _ in range(5):
            j=pp.argmax(); i.append((1/f[j],pp[j])); pp[np.abs(f-f[j])<0.06]=0
        print(e,c,'Kp',o.p['KEPMAG'],'shape',o.img.shape,'nok',o.ok.sum(),'t %.2f-%.2f'%(t[0],t[-1]),'flux %.0f'%fl,'cen-wcs',' roll %.2f'%np.diff(np.percentile(o.s[g],[1,99]))[0],'rms %.0f ppm'%(np.std(r)*1e6),'LS:',' '.join(f'{a:.3f}d({b:.2f})' for a,b in i),flush=True)
        n+=1

