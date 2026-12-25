# is a claimed clock locked to the star's rotation? phase of the rotation wave at the claimed dip times, sector by sector
import sys; from run import *
for a in sys.argv[1].split(','):
    no=int(a); r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz=float(r.period_d),float(r.t0_btjd); g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); PK=json.load(open(B+'picks.json'))
    for s in PK[str(tic)]:
        S=load(tic,s,g,r)
        if not 0.6<S.scale<1.6: continue
        S=clean(S,[(P,tz,float(r.dur_h))]); y=S.f3/np.median(S.f3)-1; f=np.arange(0.2,6,0.002); A=bsp(S.t,5.0); y=y-A@np.linalg.lstsq(A,y,rcond=None)[0]; p=LombScargle(S.t,y).power(f,method='fast'); f0=f[np.argmax(p)]; ff=np.linspace(f0-.01,f0+.01,81); f0=ff[np.argmax(LombScargle(S.t,y).power(ff))]
        tm=tz+P*np.round((np.median(S.t)-tz)/P); X=np.c_[np.sin(2*np.pi*f0*(S.t-tm)),np.cos(2*np.pi*f0*(S.t-tm))]; c=np.linalg.lstsq(X,y,rcond=None)[0]; amp=np.hypot(*c); ph=np.degrees(np.arctan2(c[0],-c[1])) # 0 = wave minimum at the dip
        print('L%02d S%d strongest wave f=%.4f/d (P=%.4f d) amplitude %.0f ppm; P_claim*f=%.3f; wave phase at the dip %.0f deg from its minimum'%(no,s,f0,1/f0,amp*1e6,P*f0,ph),flush=True)
