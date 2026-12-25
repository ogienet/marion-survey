# fold with accepted events only, local straight line per event, to look at the shape by eye
import sys; from loc import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
PA=json.load(open(B+'picks_all.json')); nos=[int(x) for x in sys.argv[1].split(',')]; fig,ax=plt.subplots(2,(len(nos)+1)//2,figsize=(4.6*((len(nos)+1)//2),7)); ax=np.atleast_1d(ax).ravel()
for a,no in zip(ax,nos):
    r,g,P,tz,dur,Ss=prepare(no,PA.get(str(int(LIST[LIST.no==no].tic.iloc[0])))); E=clock(Ss,P,tz,dur)[2]; X=[];Y=[];W=[]; D=dur/24
    for S in Ss:
        ks=E[E[:,4]==S.s,0]
        if not len(ks): continue
        m=~in_clock(S.t,P,tz,dur,0.01+S.exp/2)&~S.oth; y=getattr(S,S.best); c=np.linalg.lstsq(S.A[m],y[m],rcond=None)[0]; q=y-S.A@c; n=np.round((S.t-tz)/P); ph=S.t-tz-n*P; k=np.isin(n,ks)&(np.abs(ph)<5*D)&~S.oth
        for e in np.unique(n[k]):
            j=k&(n==e); o=j&(np.abs(ph)>0.65*D+S.exp/2); 
            if o.sum()>6: b=np.polyfit(ph[o],q[o],1,w=np.ones(o.sum())); X+=list(ph[j]); Y+=list(q[j]-np.polyval(b,ph[j])); W+=[1/S.sg[S.best]**2]*j.sum()
    X,Y,W=map(np.array,(X,Y,W)); ed=np.arange(-5*D,5*D+1e-9,D/3); i=np.digitize(X,ed)-1; ok=(i>=0)&(i<len(ed)-1); w=np.bincount(i[ok],W[ok],len(ed)-1); yb=np.bincount(i[ok],(W*Y)[ok],len(ed)-1)/w; a.errorbar((ed[1:]+ed[:-1])*12,yb*1e6,1e6/np.sqrt(w),fmt='o',ms=4); a.axvspan(-dur/2,dur/2,color='r',alpha=.12); a.axhline(0,c='k',lw=.5); a.set_title('L%d TIC%d P=%.3f, %d dips'%(no,r.tic,P,len(E)),fontsize=9)
plt.tight_layout(); plt.savefig(B+'plots/fold_%s.png'%sys.argv[2],dpi=65)
