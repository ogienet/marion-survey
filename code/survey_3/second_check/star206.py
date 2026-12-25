import run_sig as rs
from run_sig import *
e=206215704; P1,T1,D1=2.90893,2146.286,0.9/24; rows=list(LIST[LIST.epic==e].itertuples()); cs=[3]; ch=CH[str(e)]
own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
for dur in (0.7,1.0,1.4,1.9,2.5):
    L=lcset(own,dur/24); F=lcset(S,dur/24); b=[]
    for X in (L,F):
        best=(0,)
        for P in np.arange(2.2454,2.2654,0.0004):
            T0=2145.434+np.arange(-0.06,0.061,0.005); d,er,n=clock_fast(X,P,T0); z=d/er; j=np.nanargmax(z)
            if z[j]>best[0]: best=(z[j],P,T0[j],d[j]*1e6,n[j])
        b.append(best)
    print('P=2.2554 signal, dur %.1f h: own z %.1f P %.4f T0 %.3f depth %.0f n %d | sff z %.1f P %.4f T0 %.3f depth %.0f n %d'%(dur,*b[0],*b[1]))
P2,T2,D2=2.2554,b[0][2],1.4/24
for nm,mask in (('claimed line, nothing masked',None),('claimed line, 2.2554-d dips masked',[(P2,T2,D2)])):
    L=lcset(own,D1,mask); F=lcset(S,D1,mask); a=stats(L,P1,T1,D1,300); s=stats(F,P1,T1,D1,300)
    print(nm,': own %.0f+-%.0f sig %.1f (n %d) deepest other %.0f rank %d/%d zcal %.1f | sff %.0f+-%.0f sig %.1f deepest other %.0f rank %d zcal %.1f'%(a['depth']*1e6,a['err']*1e6,a['sig'],a['ndips'],a['deepest_other']*1e6,a['rankd'],a['n_other'],a['zcal'],s['depth']*1e6,s['err']*1e6,s['sig'],s['deepest_other']*1e6,s['rankd'],s['zcal']))
L=lcset(own,D2,[(P1,T1,D1)]); F=lcset(S,D2,[(P1,T1,D1)]); a=stats(L,P2,T2,D2,300); s=stats(F,P2,T2,D2,300)
print('2.2554-d clock with claimed line masked: own %.0f+-%.0f sig %.1f deepest other %.0f rank %d/%d | sff %.0f+-%.0f sig %.1f deepest other %.0f rank %d'%(a['depth']*1e6,a['err']*1e6,a['sig'],a['deepest_other']*1e6,a['rankd'],a['n_other'],s['depth']*1e6,s['err']*1e6,s['sig'],s['deepest_other']*1e6,s['rankd']))
k=np.arange(24); t=T1+k*P1; ph=(t-T2+P2/2)%P2-P2/2; print('claimed dips: hours from nearest 2.2554-d dip:',np.round(ph*24,1)); 
x=dips(lcset(own,D1),P1,T1,1.2); print('depth of claimed dips:',[(a[1],round(a[3]*1e6)) for a in x])
