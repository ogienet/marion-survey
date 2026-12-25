"""list D: same-phase test: every dip against the same measurement in the other turns between thruster firings at the same phase"""
from twod import *
for no,tt in ((901,[2566.066,2627.604]),(902,[2835.850,2869.685]),(903,[2836.291,2877.650]),(904,[3268.368,3313.313])):
    e,cl=EP[no]; R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); H=R['H']; s=f'#{no} {H} h:'
    for t,c in zip(tt,cl):
        C,Q,own,S,E=curves(e,c,ts=[x for x,y in zip(tt,cl) if y==c]); th=Q.thr2; i=np.searchsorted(th,t)-1; rel=(t-th[i])*24
        for nm in ('PLD','K2SFF'):
            l=C[nm](H); z,sg,ok=strength(l,[x for x,y in zip(tt,cl) if y==c]); v=[]
            for k in range(-60,61):
                if abs(k)*THRP<H/24+.05: continue
                x=t+k*THRP; j=int(round((x-l.tc[0])/l.step))
                if 0<=j<len(z) and np.isfinite(z[j]) and min(abs(x-y) for y in tt)>.3 and not (no==901 and min(abs(((x-2566.066+7.7)%15.385)-7.7),9)<.3): v.append(z[j])
            j=int(round((t-l.tc[0])/l.step)); a=z[j]; s+=f' {nm} {t:.2f} ({rel:.1f} h after a firing): {a:.1f} sigma, same phase in {len(v)} other turns: highest {max(v):.1f}, lowest {min(v):.1f};'
    print(s,flush=True)
