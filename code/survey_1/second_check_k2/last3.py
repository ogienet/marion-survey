"""line 24: where is the first dip?  line 6/22: do late dips drift in time?  best shift per dip and per third"""
import sys, run_sig as rs
from run_sig import *
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
for no in [int(x) for x in sys.argv[1:]]:
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; off=np.arange(-0.12,0.1201,0.01)
    for lab,qs in (('own',own),('sff',S)):
        L=lcset(qs,dur,oth) if oth else lcset(qs,dur); a=stats(L,P,T0,dur,200); out=[]; T=[]
        for o in L:
            k,tk=events(P,T0,o.tc[0],o.tc[-1])
            for t in tk:
                i=np.round((t+off-o.tc[0])/o.step).astype(int); i=np.clip(i,0,len(o.tc)-1); d=np.where(o.D[i]>.25*o.full,-o.N[i]/np.maximum(o.D[i],1e-9),np.nan); T.append((t,d,o.seff/np.sqrt(np.maximum(o.D[i],1e-9))*a['rand_std']))
        n=len(T)
        if n<=12: 
            for t,d,s in T:
                if np.isfinite(d).any(): j=np.nanargmax(d/s); out.append(f'{t:.2f}: at clock {d[12]*1e6:.0f}, best {d[j]*1e6:.0f}+-{s[j]*1e6:.0f} at {off[j]*24:+.1f} h')
        for q in range(3):
            X=T[q*n//3:(q+1)*n//3]; num=np.nansum([d/s**2 for t,d,s in X],0); den=np.nansum([np.isfinite(d)/s**2 for t,d,s in X],0); z=num/np.sqrt(den); j=np.argmax(z); out.append(f'third {q+1}: at clock {num[12]/den[12]*1e6:.0f}+-{1e6/np.sqrt(den[12]):.0f}; best {num[j]/den[j]*1e6:.0f} at {off[j]*24:+.1f} h (z {z[j]:.1f})')
        print(f'#{no} {lab}:',' | '.join(out))
