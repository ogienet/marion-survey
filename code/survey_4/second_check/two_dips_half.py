"""lines with three dips: light at half and a third of the clock"""
from meas import *
for i,P,T0,T in ((1001,36.5528,2319.710,6.5),(1011,91.9301,2319.699,7.0),(1019,50.3336,3288.100,6.2)):
    l=line(i); R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(l.e)+([(2319.71,l.dur,0)] if i==1001 else [])
    for m in (2,3):
        s=f'{i} P/{m} = {P/m:.3f} d:'
        for c in l.camps:
            o=scanit(R[c]['PLD'],T/24,D); e=scanit(R[c]['EVE'],T/24,D)
            for k in range(-200,200):
                if k%m==0: continue
                x=T0+k*P/m
                if o.tc[0]+.1<x<o.tc[-1]-.1:
                    j=at(o,x); jj=at(e,x); s+=f" [C{c} {x:.2f}: {f0(-o.N[j]/o.D[j])}+-{f0(o.sd/np.sqrt(o.D[j]))}, EVEREST {f0(-e.N[jj]/e.D[jj])}+-{f0(e.sd/np.sqrt(e.D[jj]))}]" if o.D[j]>.2*o.full else f' [C{c} {x:.2f}: no data]'
        print(s)
