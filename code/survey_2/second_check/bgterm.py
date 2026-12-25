"""loss image = a * star image + b * constant (sky) [+ named neighbours]; noise covariance from random other clocks"""
import sys, run_sig as rs
from run_sig import *
from where import lossfun
from pixels import scene
EX={int(k):[tuple(v)] for k,v in json.load(open(B+'out/extra.json')).items()}
def go(no,nbmax=0,nn=500):
    r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); ch=CH[str(e)]; P,T0,dur=r.period_d,r.t0_bkjd,r.dur_h/24; oth=[(x.period_d,x.t0_bkjd,x.dur_h/24) for x in LIST.itertuples() if x.epic==e and x.no!=no]+EX.get(e,[])
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset(own,dur,oth) if oth else lcset(own,dur); a=nullscan(L,P,T0,dur); Tb=T0+a['claimr'][2]; rng=np.random.default_rng(4); cl=[]
    while len(cl)<nn: P1=P*(1+rng.uniform(-.12,.12)); cl.append((P1,T0+rng.uniform(0,P1)))
    for q,l in zip(own,L):
        o=q.o; f,shp=lossfun(q,l,dur); k,tk=events(P,Tb,l.tc[0],l.tc[-1]); I=f(tk); NU=[]
        for P1,T1 in cl:
            k,t1=events(P1,T1,l.tc[0],l.tc[-1]); ph=(t1-Tb+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+.03]
            if len(t1): NU.append(f(t1)*np.sqrt(len(t1)/len(tk)))
        NU=np.array(NU); G=gaia_px(o,e,EPOCH[q.c]); sc=scene(o,G,*((G.px[0],G.py[0]) if e==247094147 else ch[str(q.c)]['cen'])); ps=sc['psf']; x0,y0=sc['x0'],sc['y0']; yy,xx=np.mgrid[0:shp[0],0:shp[1]]; use=(o.val&((xx-x0)**2+(yy-y0)**2<5.5**2)).ravel()
        U=NU[:,use]; C=U.T@U/len(U); d=np.diag(C).copy(); C=.97*C+.03*np.diag(d)+np.eye(len(C))*.02*np.median(d); Ci=np.linalg.inv(C)*(len(U)-len(C)-2)/len(U); v=I[use]; T=[ps(x0,y0).ravel()[use]]; nm=['star']
        T.append(np.ones(use.sum())); nm.append('sky')
        if nbmax:
            for j in range(1,len(G)):
                if G.sep[j]<14 and G.phot_g_mean_mag[j]-G.phot_g_mean_mag[0]<nbmax: T.append(ps(G.px[j]+sc['shift'][0],G.py[j]+sc['shift'][1]).ravel()[use]); nm.append(f"star at {G.sep[j]:.1f}\" (dG {G.phot_g_mean_mag[j]-G.phot_g_mean_mag[0]:+.1f})")
        M=np.array(T).T; H=M.T@Ci@M; Hi=np.linalg.inv(H); x=Hi@(M.T@Ci@v); er=np.sqrt(np.diag(Hi)); X=(Hi@(M.T@Ci@U.T)).std(1); er=np.maximum(er,X); only=lambda i:(M[:,i]@Ci@v)/np.sqrt(M[:,i]@Ci@M[:,i])
        print(f"#{no} {e} c{q.c}: "+'; '.join(f"{n}: {a:.2f}+-{s:.2f} e/s ({a/s:+.1f}s; alone {only(i):+.1f}s)" for i,(n,a,s) in enumerate(zip(nm,x,er))),flush=True)
for a in sys.argv[1:]:
    n,_,m=a.partition(':'); go(int(n),float(m or 0))
