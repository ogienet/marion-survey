"""line 904: (1) every turn between two firings: how many show a dip as strong as the claimed ones at the same phase; (2) sawtooth (drop at a firing, slow return until the next) fitted to every turn: how special is dip 1; (3) is the depth of a turn linked to the size of the pointing step"""
from twod import *
e,c=212087708,16; C,Q,own,S,E=curves(e,c,ts=TIMES[904]); th=Q.thr2; th=np.array([th[0]]+[b for a,b in zip(th[:-1],th[1:]) if b-a>.1]); d=np.diff(th); print('firings',len(th),'usual step (h) %.2f'%(np.median(d)*24), 'share of steps of 5.4-6.3 h %.2f'%np.mean((d*24>5.4)&(d*24<6.3)))
ts=[3268.375,3313.310]
for nm in C:
    for H in (3.0,5.0):
        l=C[nm](H); z,sg,ok=strength(l,TIMES[904]); s=f'{nm} {H} h: '
        for t in ts:
            i=np.searchsorted(th,t)-1; ph=(t-th[i]); v=[]
            for k in range(len(th)-1):
                x=th[k]+ph
                if min(abs(x-y) for y in ts)<.2 or not .2<d[k]<.3: continue
                j=int(round((x-l.tc[0])/l.step))
                if 0<=j<len(z) and np.isfinite(z[j]): v.append(z[j])
            j=int(round((t-l.tc[0])/l.step)); w=slice(j-4,j+5); a=np.nanmax(z[w]); v=np.array(v); s+=f'dip {t:.2f} ({ph*24:.1f} h after a firing) {a:.1f} sigma, other turns at the same phase: {np.sum(v>=a)} of {len(v)} as strong, {np.sum(v<=-a)} as strong upward, rms {v.std():.2f}; '
        print(s,flush=True)
for nm,q in (('PLD',Q),('K2SFF',S),('EVEREST',E)):
    l=C[nm](4.2); A=[]
    for k in range(len(th)-1):
        if not .2<d[k]<.3: continue
        m=(l.t>th[k]+.01)&(l.t<th[k+1]-.01)
        if m.sum()<9: continue
        X=np.zeros(len(l.t)); X[m]=1-(l.t[m]-th[k])/d[k]; a,zz=tfit(l,X); A.append((th[k],a,zz))
    A=np.array(A); sd=1.4826*np.median(np.abs(A[:,2]-np.median(A[:,2]))); A[:,2]/=sd; i=int(np.argmin(np.abs(A[:,0]-(3268.375-.075)))); o_=np.argsort(-A[:,2]); print(f"{nm}: sawtooth of {len(A)} turns; the turn of dip 1 (from {A[i,0]:.3f}) {A[i,1]*1e6:.0f} ppm {A[i,2]:.1f} sigma, rank {int((A[:,2]>=A[i,2]).sum())}; strongest down "+' '.join(f'{A[j,0]:.2f}:{A[j,1]*1e6:.0f}({A[j,2]:.1f})' for j in o_[:8])+' ; strongest up '+' '.join(f'{A[j,0]:.2f}:{A[j,1]*1e6:.0f}({A[j,2]:.1f})' for j in o_[::-1][:6]))
