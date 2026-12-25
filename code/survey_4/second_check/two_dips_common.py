"""mean profile of many stars around the times of the good lines: quiet stars and noisy (faint) stars apart, K2SFF curves"""
from others import *
def prof(c,x,not_,W=.5,dt=1.0,mask=.2):
    P=[];S=[]
    for e,t,y in stars(c):
        if e==not_: continue
        A=spl(t,dt); m=np.abs(t-x)<mask; g=np.ones(len(t),bool)
        for _ in range(5): k=np.linalg.lstsq(A[g&~m],y[g&~m],rcond=None)[0]; r=y-A@k; s=1.4826*np.median(np.abs(r[g&~m])); g=np.abs(r)<4*s
        v=[np.median(r[(t>=u)&(t<u+.0625)]) if ((t>=u)&(t<u+.0625)).sum()>=2 else np.nan for u in np.arange(x-W,x+W-.01,.0625)]; P.append(v); S.append(s)
    return np.array(P)*1e6,np.array(S)*1e6
for i,x,c in ((1016,3395.84,17),(1016,2459.24,6),(1020,2344.18,5),(1020,3432.73,18),(1001,2356.26,5),(1001,3452.83,18),(1003,2312.99,5),(1003,3294.30,16),(1009,2328.84,5),(1009,3442.31,18),(1025,2411.29,6),(1025,3371.38,17),(1018,2333.26,5),(1018,3446.71,18),(1019,3288.10,16),(1019,3338.43,16),(1019,3439.10,18),(1011,2319.67,5),(1011,3422.86,18)):
    P,S=prof(c,x,line(i).e); 
    for nm,k in (('quiet',S<110),('noisy',(S>=110)&(S<700))):
        if k.sum()<3: continue
        print(i,f'C{c} {x} {nm} stars {k.sum()} (point noise {np.median(S[k]):.0f}), median profile, 1.5 h steps from -12 h:',' '.join('.' if not np.isfinite(a) else f'{a:.0f}' for a in np.nanmedian(P[k],0)))
