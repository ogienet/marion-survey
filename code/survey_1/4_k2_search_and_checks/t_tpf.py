import sys,time,gzip,io; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,numpy as np
from astropy.io import fits
for e,c in [(249631677,15),(210693462,4),(246393474,12)]:
    t0=time.time(); b=K.get(K.u_tp(e,c)); t1=time.time()
    if b is None: print(e,c,None); continue
    h=fits.open(io.BytesIO(gzip.decompress(b)),memmap=False); t2=time.time(); d=h[1].data; print(e,c,len(b)/1e6,'MB',round(t1-t0,2),round(t2-t1,2),d['FLUX'].shape,d.names); print({k:h[1].header.get(k) for k in ['1CRV4P','2CRV4P','1CRPX4','2CRPX4','GAIN','READNOIS','NUM_FRM']}, h[2].data.shape, (h[2].data&2).sum()//2)
    f=d['FLUX'].astype('f8'); im=np.nanmedian(f,0); print(np.round(im,0).astype(int) if im.size<200 else im.shape)
