"""depth in thirds of the data, by roll position and by time since the last thruster firing (own data and K2SFF)"""
import sys, run_sig as rs
from run_sig import *
def go(no):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset(own,dur); F=lcset(S,dur); a=stats(L,P,T0,dur,400); b=stats(F,P,T0,dur,400); ev=dips(L,P,T0+a['off'],a['rand_std']); ef=dips(F,P,T0+a['off'],b['rand_std'])
    t=np.array([x[2] for x in ev]); d=np.array([x[3] for x in ev]); s=np.array([x[4] for x in ev]); out=[]
    ph=[];sp=[]
    for x in ev:
        q=[q for q in own if f'c{q.c}'==x[0]][0]; j=np.searchsorted(q.thr,x[2]); ph.append((x[2]-q.thr[j-1])/THRP if j>0 else np.nan); sp.append(np.interp(x[2],q.t,(q.s-np.median(q.s))/np.percentile(np.abs(q.s-np.median(q.s)),98)))
    ph=np.array(ph); sp=np.array(sp); f=lambda m:'%.0f+-%.0f(n%d)'%(*(np.array(wmean(d[m],s[m]))*1e6),m.sum()) if m.sum() else '-'
    qs=np.quantile(t,[0,1/3,2/3,1]); print(f'#{no} {e} P={P}: thirds in time own:',' '.join(f((t>=qs[i])&(t<=qs[i+1])) for i in range(3)),'| hours after thruster 0-1.5,1.5-3,3-4.5,4.5+:',' '.join(f((ph>=i/4)&(ph<(i+1)/4 if i<3 else ph<9)) for i in range(4)),'| roll position low/mid/high:',' '.join(f((sp>=lo)&(sp<hi)) for lo,hi in ((-9,-.33),(-.33,.33),(.33,9))))
    tf=np.array([x[2] for x in ef]); df=np.array([x[3] for x in ef]); sf=np.array([x[4] for x in ef]); g=lambda m:'%.0f+-%.0f(n%d)'%(*(np.array(wmean(df[m],sf[m]))*1e6),m.sum()); print('     sff thirds:',' '.join(g((tf>=qs[i])&(tf<=qs[i+1])) for i in range(3)))
for n in sys.argv[1:]: go(int(n))
