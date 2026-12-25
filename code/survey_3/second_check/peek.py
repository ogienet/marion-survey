import glob, numpy as np, os
from astropy.io import fits
B='/home/claude/skeptic/k2r/'
for f in sorted(glob.glob(B+'data/tpf/*.gz')):
    h=fits.open(f)
    p=h[0].header; t=h[1]; d=t.data
    q=d['QUALITY']; 
    print(os.path.basename(f)[:-8], 'Kp',p.get('KEPMAG'),'Teff',p.get('TEFF'),'pm',p.get('PMTOTAL'),'ra %.5f dec %.5f'%(p['RA_OBJ'],p['DEC_OBJ']),'shape',d['FLUX'].shape,'t %.2f-%.2f'%(np.nanmin(d['TIME']),np.nanmax(d['TIME'])),'qual>0 %d'%np.sum(q>0),'ch',p.get('CHANNEL'),'proc',p.get('PROCVER'), 'naxis aper', np.sum((h[2].data&2)>0))
f=sorted(glob.glob(B+'data/sff/*.fits'))[0]
h=fits.open(f); h.info(); print(h[1].columns); print(repr(h[1].header[-40:]))
