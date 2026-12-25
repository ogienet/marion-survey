import time; T=time.time()
from lib import *
import glob, sys
print('import',time.time()-T)
for f in sorted(glob.glob(B+'data/tpf/*.gz')):
    e,c=os.path.basename(f)[:-8].split('-c'); e=int(e);c=int(c)
    T=time.time(); o=load_tpf(e,c); T1=time.time()-T
    pcok=np.isfinite(o.pc1[o.ok]).mean()
    a,b=roll_pos(o)
    g=o.g0
    ra,dec=o.p['RA_OBJ'],o.p['DEC_OBJ']; px,py=o.wcs.all_world2pix([[ra,dec]],0)[0]
    # brightest pixel near the wcs position
    yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; im=np.where(o.val,o.img,0); near=(xx-px)**2+(yy-py)**2<9
    w=np.where(near,np.clip(im,0,None),0); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
    pk=np.unravel_index(np.argmax(np.where(near,im,-1)),im.shape)
    print(e,c,'load %.2fs'%T1,'ok %d/%d'%(o.ok.sum(),len(o.t)),'pc ok %.3f'%pcok,'roll 1-99%% %.2f px, cross %.2f px'%(np.diff(np.percentile(a[g],[1,99]))[0],np.diff(np.percentile(b[g],[1,99]))[0]),'wcs %.2f %.2f'%(px,py),'cen %.2f %.2f'%(cx,cy),'peak',pk[1],pk[0],'peakflux %.0f'%im.max(),'faint bkg resid med %.1f sd %.1f'%(np.nanmedian(o.bkg[g]),np.nanstd(o.bkg[g])),'thr %d'%o.thr.sum())
