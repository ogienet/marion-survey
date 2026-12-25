"""line 1023, campaign 16: light in the outer pixels round the listed time (a passing object?)"""
from curves import *
o=load(211436113,16); roll(o); t=o.t; ok=np.isfinite(t)&o.val.any(); yy,xx=np.mgrid[0:o.img.shape[0],0:o.img.shape[1]]; w=np.where(np.isfinite(t)&(t>3262.6)&(t<3264.2))[0]; med=np.nanmedian(o.f[o.ok],0); nx=o.img.shape[1]
for i in w[::1]:
    d=np.where(o.val,o.f[i]-med,np.nan); far=np.hypot(xx-o.im0.shape[1]/2,yy-o.im0.shape[0]/2)
    if not np.isfinite(d).any(): continue
    j=np.nanargmax(d); print(f'{t[i]:.2f}:{np.nansum(d):.0f}/({j%nx},{j//nx}){np.nanmax(d):.0f}',end=' ')
print()
