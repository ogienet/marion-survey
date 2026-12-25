"""events that a blind clipping could have hidden: K2SFF light (best aperture, no clipping at all) against a 3 d running median: groups of 3 or more points in a row lower (or higher) than 6 times the point scatter and at least 400 ppm.  usage: hidden.py dir epic campaign [...]  or  hidden.py list"""
import sys, os, glob, numpy as np, pandas as pd
from astropy.io import fits
def scan(f,ext=1):
    d=fits.open(f)[ext].data; t=np.array(d['T'],float); y=np.array(d['FCOR'],float); raw=np.array(d['FRAW'],float); k=np.isfinite(t)&np.isfinite(y); t,y,raw=t[k],y[k],raw[k]; y=y/np.median(y)-1; raw=raw/np.median(raw)-1
    s=pd.Series(y); b=s.rolling(147,center=True,min_periods=20).median().values; r=y-b; sg=1.4826*np.median(np.abs(np.diff(r)-np.median(np.diff(r))))/np.sqrt(2); sg=max(sg,1.4826*np.median(np.abs(r-np.median(r)))/2.); out=[]
    for sign in (-1,1):
        i=np.where(sign*r>max(6*sg,4e-4))[0]
        if not len(i): continue
        for a in np.split(i,np.where((np.diff(i)>2)|(np.diff(t[i])>.08))[0]+1):
            if len(a)>=3: out.append((float(t[a].mean()),len(a),float(np.median(r[a])),float(np.median(raw[a])),float((t[a[-1]]-t[a[0]])*24)))
    return sg,sorted(out)
if __name__=='__main__':
    B='/home/claude/skeptic/k2r/'
    for e,c in ((220709978,8),(236344753,111),(236344753,112),(234541521,111),(234541521,112),(212087708,16)):
        sg,o=scan(f'{B}data/sff/{e}-c{c:02d}.fits'); print(e,c,f'point scatter {sg*1e6:.0f} ppm; groups: '+'; '.join(f'{a:.2f} (n {n}, {d*1e6:.0f} ppm, {h:.1f} h)' for a,n,d,rw,h in o))
