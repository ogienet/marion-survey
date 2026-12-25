"""line 903: is there a dip at half the spacing (2856.973)?  A pointing accident 0.35 d later spoiled the long spline fit there, so a local fit up to 2857.32: K2SFF points and my raw aperture sum (with roll terms)"""
from twod import *
e,c=234541521,112; t0=.5*(2836.291+2877.650); o=load_tpf(e,c); roll_pos(o); ch=CH[str(e)][str(c)]
def loc(t,y,X,t0,H,lab):
    s=tmpl(t,t0,H/24); A=np.c_[X,-s]; g=np.ones(len(t),bool)
    for _ in range(4): k=np.linalg.lstsq(A[g],y[g],rcond=None)[0]; r=y-A@k; sg=1.4826*np.median(np.abs(r[g])); g=np.abs(r)<5*sg
    C_=np.linalg.inv(A[g].T@A[g])*np.sum(r[g]**2)/(g.sum()-A.shape[1]); return k[-1],np.sqrt(C_[-1,-1]),sg,g.sum()
for H in (5.0,6.5):
    for w0 in (2855.4,2854.8):
        S=sff_quiet(e,c,ch,TIMES[903][1:])[0][3]; m=(S.t>w0)&(S.t<2857.32); x=S.t[m]-t0; X=np.vander(x,4 if w0>2855 else 5); d,er,sg,n=loc(S.t[m],S.y[m],X,t0,H,''); print(f'K2SFF {H} h from {w0}: depth at {t0:.3f} {d*1e6:.0f}+-{er*1e6:.0f} ppm (white noise; point scatter {sg*1e6:.0f}, n {n})')
        ap=aperture(o,*ch['cen'],103.2); y=np.nansum(np.where(ap>0,o.g,0),axis=(1,2)); y=y/np.nanmedian(y[o.ok])-1; m=o.g0&(o.t>w0)&(o.t<2857.32); x=o.t[m]-t0; s=o.s[m]; X=np.c_[np.vander(x,3),np.vander(s,5)[:,:-1],o.b[m]]; d,er,sg,n=loc(o.t[m],y[m],X,t0,H,''); print(f'      raw aperture sum with roll terms: {d*1e6:.0f}+-{er*1e6:.0f} ppm (point scatter {sg*1e6:.0f}, n {n})')
# a third of the spacing just after the start of the second half: 2850.076
t3=2836.291+41.359/3; S=sff_quiet(e,c,ch,TIMES[903][1:])[0][3]; m=(S.t>2849.7)&(S.t<2852.0); x=S.t[m]-t3; print(f'first point of the second half {S.t[0]:.2f}; a third of the spacing falls at {t3:.3f}:'); d,er,sg,n=loc(S.t[m],S.y[m],np.vander(x,3),t3,5.0,''); print(f'   K2SFF depth {d*1e6:.0f}+-{er*1e6:.0f}, n {n}')
i=np.where(np.isfinite(S.t)&(S.t<2850.7))[0]; print('   K2SFF points (h from there: ppm) '+' '.join(f'{(S.t[k]-t3)*24:.1f}:{S.y[k]*1e6:.0f}' for k in i[::2]))
