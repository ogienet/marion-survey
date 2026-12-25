# the stars that dim with 1011 in campaign 5: profile of each around 2319.67
from others import *
V=stars(5); 
for e,t,y in V:
    if e in (211411324,211486966,211608313,211679117,211711685,211978988,212157852):
        A=spl(t,1.0); m=np.abs(t-2319.67)<.3; g=np.ones(len(t),bool)
        for _ in range(6): c=np.linalg.lstsq(A[g&~m],y[g&~m],rcond=None)[0]; r=y-A@c; s=1.4826*np.median(np.abs(r[g&~m])); g=np.abs(r)<4*s
        print(e,f'noise {s*1e6:.0f}',' '.join(f'{np.mean(r[(t>=u)&(t<u+.0625)])*1e6:.0f}' if ((t>=u)&(t<u+.0625)).any() else '.' for u in np.arange(2319.67-.5,2319.67+.5,.0625)))
