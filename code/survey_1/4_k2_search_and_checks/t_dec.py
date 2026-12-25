import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import numpy as np,pandas as pd,k2lc as K,phot
d=pd.read_parquet('/home/claude/marion/k2/data/k2targets.parquet').drop_duplicates('epic_number').set_index('epic_number')
for e,c in [(212314606,6),(206267402,3),(249476249,15),(212875524,17)]:
    p=phot.parse(K.get(K.u_tp(e,c))); r=phot.lightcurve(p,d.ra[e],d.dec[e]); x,y=r['x'],r['y']; g=r['good']&~r['thr']
    print(e,c,'POS finite',np.isfinite(x).mean().round(2),'std',np.nanstd(x[g]).round(3),np.nanstd(y[g]).round(3),'range',np.nanpercentile(x[g],[1,50,99]).round(2),'thr',r['thr'].sum(),'good',g.sum(),'npix',r['npix'],'cen',round(r['cx'],2),round(r['cy'],2),'pred',round(r['px'],2),round(r['py'],2))
    raw=r['lc']['best'][0]; yc,s=phot.decor(r,raw); print('   raw std',np.nanstd(raw[g]).round(4),'1-cad diff',(1.48*np.nanmedian(np.abs(np.diff(raw[g])))/1.414).round(5),'dec resid',round(s,5),'dec diff',(1.48*np.nanmedian(np.abs(np.diff(yc[np.isfinite(yc)])))/1.414).round(5))
