from twod import *
e,c=234541521,112; o=load_tpf(e,c); roll_pos(o); q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c][0]; r=clean(q,[(2857.2,1.4),(2877.65,.2)]); S=sff_campaign(e,c,CH[str(e)][str(c)]); rs_=clean(S,[(2857.2,1.4),(2877.65,.2)])
ap=aperture(o,*CH[str(e)][str(c)]['cen'],103.2); raw=np.nansum(o.f*(ap>0),axis=(1,2)); m=np.nanmedian(raw[o.ok]); far=o.val&(ap==0); med=np.nanmedian(o.f,0); fpix=np.nansum(np.where(far,o.f-med,0),axis=(1,2)); bk=np.nanmedian(o.bkgpipe,axis=(1,2)); faint=np.nanmedian(np.where(o.faint,o.f,np.nan),axis=(1,2))
i=np.where(np.isfinite(o.t)&(o.t>2854.8)&(o.t<2860.2))[0]
print('time, raw ppm, my curve ppm, K2SFF ppm, sum of the pixels outside the aperture minus their median (e/s), pipeline sky, faint pixels, roll s, b, flag')
for k in i[::4]:
    j=int(np.argmin(np.abs(q.t-o.t[k]))); a=f'{r[j]*1e6:7.0f}' if abs(q.t[j]-o.t[k])<.004 else '      -'; j=int(np.argmin(np.abs(S.t-o.t[k]))); b=f'{rs_[j]*1e6:7.0f}' if abs(S.t[j]-o.t[k])<.004 else '      -'
    print(f"{o.t[k]:9.3f} {(raw[k]/m-1)*1e6:8.0f} {a} {b} {fpix[k]:8.0f} {bk[k]:7.1f} {faint[k]:7.1f} {o.s[k]:6.2f} {o.b[k]:6.2f} {o.q[k]}")
