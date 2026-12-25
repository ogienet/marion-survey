"""own loader for K2 target pixel files; own list of single dips.  Written for this check (k2w)."""
import numpy as np, pandas as pd, os, sys, time, json, pickle, warnings
from astropy.io import fits
warnings.filterwarnings('ignore')
B='/home/claude/skeptic/k2w/'
CAD=0.0204336; EXPO=CAD*0.98
# attitude tweak, safe mode, coarse point, earth point, zero crossing, desaturation, argabrightening, manual exclude, module argabrightening, detector anomaly, no fine point, no data, thruster firings
BAD=1|2|4|8|16|32|64|256|4096|16384|32768|65536|524288|1048576
THR=524288|1048576
ROLLB=131072|262144
L=pd.read_csv(B+'list.csv',dtype=str)
class Line: pass
LINES=[]
for _,r in L.iterrows():
    o=Line(); o.id=int(r.id); o.e=int(r.epic); o.camps=[int(x) for x in r.campaigns.split('/')]; o.tt=[float(x) for x in r.dip_times_bkjd.split()]; o.dur=float(r.length_h)/24; LINES.append(o)
def line(i): return [l for l in LINES if l.id==i][0]
def dips_of(e): return [(t,l.dur,l.id) for l in LINES if l.e==e for t in l.tt]
class T: pass
def load(e,c):
    h=fits.open(f'{B}data/tpf/{e}-c{c:02d}.fits.gz'); d=h[1].data; o=T(); o.e=e; o.c=c
    o.t=np.array(d['TIME'],float); o.cad=np.array(d['CADENCENO'],int); o.q=np.array(d['QUALITY'],int)
    f=np.array(d['FLUX'],float); o.fb=np.array(d['FLUX_BKG'],float); o.fe=np.array(d['FLUX_ERR'],float)
    o.pc1=np.array(d['POS_CORR1'],float); o.pc2=np.array(d['POS_CORR2'],float)
    o.p=h[0].header; o.hdr=h[1].header; o.apm=h[2].data; o.kp=o.p.get('KEPMAG') or 99.; o.ch=o.p['CHANNEL']; o.mod=o.p.get('MODULE'); o.out=o.p.get('OUTPUT')
    ok=np.isfinite(o.t)&((o.q&BAD)==0)
    val=np.isfinite(f[ok]).mean(0)>0.95; o.val=val
    o.ok=ok&np.isfinite(f[:,val]).all(1)
    o.f=f; o.thr=(o.q&THR)>0
    med=np.nanmedian(f[o.ok],0); med[~val]=np.nan; lim=np.nanpercentile(med,30); fa=val&(med<=lim); o.faint=fa
    o.bkg=np.nanmedian(f[:,fa],1)        # leftover sky, cadence by cadence
    b=pd.Series(np.where(o.ok,o.bkg,np.nan)); o.bkgs=b.rolling(49,center=True,min_periods=5).median().interpolate(limit_direction='both').values
    o.g=f-o.bkgs[:,None,None]; o.img=np.nanmedian(o.g[o.ok],0); o.im0=np.where(val,o.img,0)
    return o
