from twod import *
def ver_pld(o,e,ch,r,dt,l1,l2,ts,c=0):
    ap=aperture(o,*ch['cen'],r); g=o.g0; t=o.t[g]; y=np.nansum(o.g[g]*ap,axis=(1,2)); med=np.median(y); y=y/med-1; A1,A2=pld.regress(o,ap,g,5,16); S=spline_basis(t,dt); q=Camp(); q.c=c; q.t=t; q.y=y; q.A=np.hstack([S,A1,A2]); q.pen=np.r_[np.zeros(S.shape[1]),np.full(A1.shape[1],l1),np.full(A2.shape[1],l2)]; q.good,q.sg,_=pld.clip(y,q.A,q.pen,DN.get(int(e),4.5)); return regood(q,ts)
