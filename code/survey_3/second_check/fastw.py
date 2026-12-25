"""stars with a fast brightness wave: exact period of the wave (three curves of different aperture and K2SFF), against the listed clock"""
from analyse import *
from astropy.timeseries import LombScargle
for e,c,P0,Pc in ((246645815,13,0.7645,0.76459),(247230044,13,0.2119,0.63566),(210814335,4,0.5063,0.50667),(211977843,5,4.587,0.96685),(211977843,18,4.587,0.96685)):
    o=load_tpf(e,c); roll_pos(o); g=o.g0; G=gaia_px(o,e,EPOCH[c]); t=o.t[g]; r_=[]
    for rad in (1.5,2.1,3.0):
        A=aperture(o,G.px[0],G.py[0],rad); y=np.nansum(o.g[g]*A,axis=(1,2)); y=y/np.median(y)-1; M=design(t,6.0,o.s[g],o.b[g],5.0,4); gd,sg,r=robust_fit(y,M,up=8,dn=20); r_.append((f'r{rad}',t[gd],r[gd]))
    ts,ys,_,_=sff(e,c); ys=ys/np.median(ys)-1; M=spline_basis(ts,6.0); gd,sg,r=robust_fit(ys,M,up=8,dn=20); r_.append(('K2SFF',ts[gd],r[gd])); s=f'{e} c{c} listed clock {Pc}: '
    for nm,tt,yy in r_:
        T=tt[-1]-tt[0]; out=[]
        for h in (1,2,3):
            f0_=h/P0; f=np.arange(f0_-1.5/T,f0_+1.5/T,0.005/T); ls=LombScargle(tt,yy); p=ls.power(f); j=int(np.argmax(p)); th=ls.model_parameters(f[j]); a=np.hypot(*th[1:3]); res=yy-ls.model(tt,f[j]); sf=np.sqrt(6)/np.pi/T*np.std(res)/np.sqrt(len(tt))*np.sqrt(2)/max(a,1e-9); out.append(f"h{h} {h/f[j]:.5f}+-{h/f[j]**2*sf:.5f} d amp {a*1e6:.0f}")
        s+=f"\n    {nm}: "+' | '.join(out)
    print(s,flush=True)
