"""star of line 809: all single dips and brightenings above 4 sigma in my curve, with length, and the same in the roll model and K2SFF; gaps of the campaign; best clocks through the dips"""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
e,c=201629650,1; o=load_tpf(e,c); t=o.t[o.ok]; g=np.where(np.diff(t)>.25)[0]; print('data',t[0],t[-1],'gaps',[(round(t[i],2),round(t[i+1],2)) for i in g])
C,Q,own=curves(e,c); L={nm:{h:C[nm](h,[]) for h in HH} for nm in C}; Z={nm:{h:strength(L[nm][h],())[0] for h in HH} for nm in C}
tc=L['PLD'][1.0].tc; A=np.array([np.where(np.isfinite(Z['PLD'][h]),Z['PLD'][h],0) for h in HH])
for sg,lab in ((1,'dips'),(-1,'brightenings')):
    U=A*sg; u=U.max(0).copy(); out=[]
    while True:
        i=int(np.argmax(u))
        if u[i]<4.0 or len(out)>24: break
        h=HH[int(np.argmax(U[:,i]))]; d=-L['PLD'][h].N[i]/L['PLD'][h].D[i]; v=[]
        for nm in ('roll','K2SFF'):
            l=L[nm][h]; j=int(round((tc[i]-l.tc[0])/l.step)); w=slice(max(0,j-3),j+4); zz=Z[nm][h][w]; v.append(float(np.nanmax(zz*sg)) if np.isfinite(zz).any() else np.nan)
        out.append((tc[i],h,d,u[i],*v)); u[np.abs(tc-tc[i])<max(.3,h/24)]=-9
    print(lab,len(out)); print('\n'.join(f"   {a[0]:.3f} {a[1]}h {a[2]*1e6:.0f} ppm z{a[3]:.1f} roll {a[4]:.1f} K2SFF {a[5]:.1f}; days after the last start {a[0]-max([t[0]]+[t[i+1] for i in g if t[i+1]<a[0]]):.2f}" for a in sorted(out)))
