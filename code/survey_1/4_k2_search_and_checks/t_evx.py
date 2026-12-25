import sys,io; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,numpy as np
from astropy.io import fits
b=K.get(K.u_ev(228740289,102)); h=fits.open(io.BytesIO(b),memmap=False); h.info()
for i in (2,3,4): print(i,h[i].header.get('EXTNAME'),h[i].columns if hasattr(h[i],'columns') else h[i].data.shape)
hd=h[1].header; print({k:hd[k] for k in hd if k.startswith(('LAMB','PLDORD','MODEL','APNAME','BRKPT','CDPP','GP','NEIGH','CDIVS','LEPS','BPAD'))})
