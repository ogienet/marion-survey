"""line 903: centre, length and depth of the 10% eclipse, from the raw light (EVEREST raw column, K2SFF corrected) with a local slope"""
from twod import *
e=234541521; d=fits.open(f'{B}data/eve/{e}-c112.fits')[1].data; t=np.array(d['TIME'],float); y=np.array(d['FRAW'],float); k=np.isfinite(t)&np.isfinite(y)&(np.abs(t-2857.46)<.55); t=t[k]; y=y[k]/np.nanmedian(d['FRAW'])-1; ts_,ys,arc,raw=sff(e,112,1); k=np.abs(ts_-2857.46)<.55
for nm,tt,yy in (('EVEREST raw',t,y),('K2SFF',ts_[k],ys[k]/np.median(ys)-1)):
    b=(9e9,)
    for tc in np.arange(2857.44,2857.481,.002):
        for T in np.arange(5.6,7.61,.1)/24:
            for f in np.arange(0,.91,.05):
                A=np.c_[np.ones(len(tt)),tt-2857.46,-trapz(tt,tc,T,f)]; q,res,_,_=np.linalg.lstsq(A,yy,rcond=None); r=yy-A@q; s=np.sum(np.abs(r))
                if s<b[0]: b=(s,tc,T*24,f,q[2],np.median(np.abs(r))*1.48)
    print(nm,f'centre {b[1]:.3f}, first to last contact {b[2]:.1f} h, flat share {b[3]:.2f}, depth {b[4]*100:.2f}%, typical misfit {b[5]*1e6:.0f} ppm')
t1,t2=2836.291,2877.653; P=t2-t1; print(f'P {P:.3f} d; the deep eclipse lies {(2857.46-t1):.3f} d after the first listed dip = phase {(2857.46-t1)/P:.4f}; earlier and later ones at {2857.46-P:.2f} and {2857.46+P:.2f}; data {2823.34}-{2897.46}')
