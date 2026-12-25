"""the two moments of campaign 16 that K2SFF leaves out: do the other stars of the list dim there (EVEREST and own raw sums with my correction)?"""
from meas import *
S={}
for l in LINES:
    if 16 in l.camps and l.e not in S: S[l.e]=l.id
for x,T,me in ((3330.93,7.0,212157852),(3263.18,4.5,211436113)):
    z1=[];z2=[];names=[]
    for e,i in S.items():
        R=pickle.load(open(f'{B}out/cv_{i}.pkl','rb')); D=dips_of(e); a=[]
        for k in ('EVE','PLD'):
            q=R[16][k]; s=scanit(q,T/24,D,step=0.02); j=at(s,x); a.append((float(s.z[j]/s.sd),float(-s.N[j]/s.D[j]),float(s.sd/np.sqrt(s.D[j]))) if s.D[j]>.2*s.full else (np.nan,)*3)
        names.append(e); z1.append(a[0]); z2.append(a[1])
    print(x,T,'h: '+' '.join(f"{e}{'*' if e==me else ''}: EVE z{a[0]:.1f} ({f0(a[1])}+-{f0(a[2])}) PLD z{b[0]:.1f} |" for e,a,b in zip(names,z1,z2)))
    k=[n!=me for n in names]; v=np.array([a[0] for a in z1])[k]; w=np.array([a[0] for a in z2])[k]; print('   others: mean z EVE %.2f (n %d), PLD %.2f'%(np.nanmean(v),np.isfinite(v).sum(),np.nanmean(w)))
