import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
S={805:(201098634,201097645,201099131,201097220,201095705,201099824),808:(229040852,229040868,229037326,229035015,229034601,229038006),821:(228739295,228739080,228739554,228739857,228739718,228739900)}
for no,L in S.items():
    e,c=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; tc=[b[2] for b in R['dips']]; print(f'#{no} same channel, {H} h; for each star: strongest dip within +-0.15 d of dip 1 | dip 2 (sigma, ppm); at the exact time')
    for k in L:
        q=[x for x in pickle.load(open(f'{B}out/Q_{k}.pkl','rb')) if x.c==c][0]; l=pld.pset([q],H/24)[0]; z,s,ok=strength(l,()); v=[]
        for t in tc: m=np.abs(l.tc-t)<=.15; u=np.where(m&np.isfinite(z),z,-9); i=int(np.argmax(u)); i0=int(round((t-l.tc[0])/l.step)); v.append(f"{u[i]:+.1f} at {l.tc[i]-t:+.2f} d ({-l.N[i]/l.D[i]*1e6:.0f}); exact {z[i0]:+.1f}")
        print(f'   {k} scatter {q.scat*1e6:.0f}: '+' | '.join(v))
