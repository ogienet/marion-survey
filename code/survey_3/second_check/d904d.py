"""line 904: does the noise of this star also show on other stars (then it can be taken off)?  and the light of the star predicted with the pixels of OTHER stars as extra regressors"""
from twod import *
from share2 import pool
e,c=212087708,16; C,Q,own,S,E=curves(e,c,ts=TIMES[904]); grid=np.arange(3262.6,3341.9,.005); H=3.0
def ser(l,ts=()): z,s,ok=strength(l,ts); d=np.where(ok,-l.N/np.maximum(l.D,1e-9),np.nan); y=np.interp(grid,l.tc,np.nan_to_num(d)); y[np.interp(grid,l.tc,ok.astype(float))<.99]=np.nan; return y
me={nm:ser(C[nm](H),TIMES[904]) for nm in C}; rows=[]
for k,q in pool(c):
    if k==e or q.scat>2e-4: continue
    y=ser(pld.pset([q],H/24)[0]); m=np.isfinite(y)&np.isfinite(me['PLD'])&np.isfinite(me['K2SFF'])&np.isfinite(me['EVEREST']); w=np.abs(y)<5*np.nanstd(y); m&=w; print(k,f'scatter {q.scat*1e6:.0f}','correlation with line 904: '+' '.join(f"{nm} {np.corrcoef(y[m],me[nm][m])[0,1]:+.2f}" for nm in ('PLD','K2SFF','EVEREST')),flush=True)
o=load_tpf(e,c); f=fits.open(f'{B}data/eve/{e}-c16.fits')[1].data; t=np.array(f['TIME'],float); y=np.array(f['FLUX'],float); g=np.isfinite(t)&np.isfinite(y); y=y/np.nanmedian(y)-1
# power of the star's own light at hours: EVEREST and K2SFF curves after a 1.5 d spline
from astropy.timeseries import LombScargle
for nm,q in (('EVEREST',E),('K2SFF',S),('PLD',Q)):
    r=clean(q,[(x,.2) for x in TIMES[904]]); m=q.good; fr=np.linspace(.8,24,6000); p=LombScargle(q.t[m],r[m]).power(fr,normalization='psd')*4/m.sum(); a=np.sqrt(np.maximum(p,0)); i=np.argsort(-a)[:1]; pk=[]; a2=a.copy()
    for _ in range(6): j=int(np.argmax(a2)); pk.append((24/fr[j],a[j]*1e6)); a2[np.abs(fr-fr[j])<.15]=0
    print(nm,'point scatter %.0f ppm;'%(np.std(r[m])*1e6),'strongest waves (period h: amplitude ppm)',' '.join(f'{x:.2f}:{z:.0f}' for x,z in pk),'; mean amplitude 1-3/d %.1f, 3-6/d %.1f, 6-12/d %.1f, 12-24/d %.1f'%tuple(np.sqrt(np.mean(a[(fr>u)&(fr<v)]**2))*1e6 for u,v in ((1,3),(3,6),(6,12),(12,24))))
