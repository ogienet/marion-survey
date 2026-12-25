from others import *
for i in (1001,1003,1009,1011,1016,1018,1019,1020,1025,1005):
    l=line(i)
    for x in l.tt:
        for c in l.camps:
            tc,Z,ids,sc=zmap(c,l.dur)
            if not tc[0]<x<tc[-1]: continue
            k=np.array([e!=l.e for e in ids]); Q=np.nan_to_num(Z[k],nan=-9); M=np.max([np.roll(Q,s,1) for s in range(-3,4)],0); n=(M>3).sum(0).astype(float); j=int(round((x-tc[0])/.02)); ok=(np.isfinite(Z[k]).sum(0)>0.6*k.sum()); 
            print(i,f'C{c} {x:.2f}: stars above 3 sigma within 1.4 h: {int(n[j])} of {k.sum()}; at all times mean {n[ok].mean():.1f}, 90% {np.percentile(n[ok],90):.0f}, 99% {np.percentile(n[ok],99):.0f}; share of times with as many {(n[ok]>=n[j]).mean():.2f}')
