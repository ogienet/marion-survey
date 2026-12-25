from base import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.wcs import WCS
def wcs(o):
    H=o.hdr; k=[i for i in range(1,20) if H.get(f'TTYPE{i}')=='FLUX'][0]; w=WCS(naxis=2)
    w.wcs.crpix=[H[f'1CRPX{k}'],H[f'2CRPX{k}']]; w.wcs.crval=[H[f'1CRVL{k}'] if f'1CRVL{k}' in H else H[f'11CRV{k}'],H[f'2CRVL{k}'] if f'2CRVL{k}' in H else H[f'12CRV{k}']]
    w.wcs.cdelt=[H[f'1CDLT{k}'],H[f'2CDLT{k}']]; w.wcs.pc=[[H[f'11PC{k}'],H[f'12PC{k}']],[H[f'21PC{k}'],H[f'22PC{k}']]]; w.wcs.ctype=['RA---TAN','DEC--TAN']; return w
def nbrs(e,c,o):
    """neighbours from the EVEREST header (EPIC catalogue): id, x, y in stamp pixels, Kp"""
    h=fits.getheader(f'{B}data/eve/{e}-c{c:02d}.fits',1); w=wcs(o); px=w.all_world2pix([[o.p['RA_OBJ'],o.p['DEC_OBJ']]],0)[0]
    nb=[(h[f'NRBY{i:02d}ID'],h[f'NRBY{i:02d}X']-h[f'NRBY{i:02d}X0'],h[f'NRBY{i:02d}Y']-h[f'NRBY{i:02d}Y0'],h[f'NRBY{i:02d}M']) for i in range(1,60) if f'NRBY{i:02d}ID' in h]
    me=[n for n in nb if n[0]==e]; x0,y0=(me[0][1],me[0][2]) if me else (px[0],px[1])
    return px,[(i,float(px[0]+x-x0),float(px[1]+y-y0),float(m) if m is not None else np.nan) for i,x,y,m in nb if i!=e]
if __name__=='__main__':
    jobs=[]
    for l in LINES:
        for c in l.camps:
            if (l.e,c) not in jobs: jobs.append((l.e,c))
    fig,ax=plt.subplots(6,8,figsize=(26,20)); ax=ax.ravel()
    for a,(e,c) in zip(ax,jobs):
        o=load(e,c); px,nb=nbrs(e,c,o); a.imshow(np.log10(np.clip(np.where(o.val,o.img,np.nan),3,None)),origin='lower',cmap='gray'); a.plot(px[0],px[1],'c+',ms=14,mew=2)
        near=[n for n in nb if -1<n[1]<o.img.shape[1] and -1<n[2]<o.img.shape[0]]
        for n in near: a.plot(n[1],n[2],'rx',ms=9); a.text(n[1],n[2],f'{n[3]:.1f}',color='r',fontsize=9)
        a.contour((o.apm&2)>0,[0.5],colors='y',linewidths=1); a.set_xlim(-.5,o.img.shape[1]-.5); a.set_ylim(-.5,o.img.shape[0]-.5); a.set_title(f'{e} c{c} Kp{o.kp:.1f} ch{o.ch}',fontsize=10)
        im=o.im0; print(e,c,f'Kp {o.kp:.2f} target at {px[0]:.2f},{px[1]:.2f} total light {im.sum():.3e} exp for Kp {1.74e5*10**(-0.4*(o.kp-12)):.2e} | in stamp:',' '.join(f'{n[0]}({n[1]-px[0]:+.1f},{n[2]-px[1]:+.1f},Kp{n[3]:.1f})' for n in sorted(near,key=lambda n:n[3])[:5]),flush=True)
    plt.tight_layout(); plt.savefig(B+'plots/stamps.png',dpi=50); plt.close()
