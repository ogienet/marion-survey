"""place of the unlisted signals of some stars (a check of the place test itself): pseudo lines"""
import vl, ev, cen, pandas as pd
from vl import *
X=[(1955,201542987,'1',19.70906,1993.213,3.2),(1953,211711685,'5/16/18',15.46240,2310.888,4.3),(1954,211711685,'5/16/18',981.355,2312.975,8.0),(1961,211970147,'5/16/18',9.91693,2306.640,1.8),(1966,211754117,'5/16/18',13.79369,2307.453,3.0),(1967,211754117,'5/16/18',24.31315,2318.849,2.0),(1973,206344313,'3',5.23270,2145.902,1.6),(1970,248604454,'14',9.76744,3081.041,2.4),(1951,211694226,'5/16/18',1.91852,2308.410,1.5)]
want=[int(x) for x in sys.argv[1:]] or [x[0] for x in X]
for no,e,c,P,T,d in X:
    if no not in want: continue
    base=vl.LIST; row=base[base.epic==e]; new=pd.concat([row,pd.DataFrame([dict(no=no,epic=e,campaigns=c,period_d=P,t0_bkjd=T,dur_h=d)])],ignore_index=True)
    import lib, analyse
    for m in (vl,ev,cen,lib): m.LIST=new
    old=vl.extra; f=lambda ee,P=P: [x for x in old(ee) if abs(x[0]/P-1)>.01]
    for m in (vl,ev,cen): m.extra=f
    S=Star(e); R=ev.run_line(S,[x for x in new.itertuples() if x.no==no][0],verbose=False); pickle.dump(R,open(f'{B}out/ev{no}.pkl','wb'))
    print('  ',no,e,f"P {P}: "+' '.join(f"{n} {f0(R[n]['d'])}+-{f0(R[n]['err'])} ({R[n]['sig']:.1f}s) {R[n]['npos']}/{R[n]['n']}" for n in NAMES if R.get(n))+' length %.1f h'%R['T_PLD'],flush=True)
    cen.run(e,S,only=[no])
    for m in (vl,ev,cen,lib): m.LIST=base
    for m in (vl,ev,cen): m.extra=old
