# fit the light loss with the target and one neighbour at once; errors from real noise pictures. also each sector alone.
import sys; from loc import *
def two(no,secs=None,rival=None,NB=160,lam=0.35,rads=(3.2,4.6),maxsep=30,skip=()):
    r,g,P,tz,dur,Ss=prepare(no,secs); Ss=[S for S in Ss if S.s not in skip]; E=clock(Ss,P,tz,dur)[2]; it=Ss[0].it; rng=np.random.default_rng(11); gap=0.03+dur/24+0.02; sh=rng.uniform(gap,P-gap,NB); F=10**(-0.4*(g['T'].values-20.44))
    LM=[]
    for S in Ss:
        kp=set(int(v) for v in E[E[:,4]==S.s,0])
        if not kp: continue
        L=lossmaps(S,P,[tz],dur,S.oth,keep=kp)[0]; N=[x for x in lossmaps(S,P,tz+sh,dur,S.oth|S.own) if x is not None]
        if L is None or len(N)<30: continue
        LM.append((S,L,np.array(N)))
    cand=[i for i in np.where((g.sep.values<maxsep)&(~g.is_t.values))[0] if F[i]>0.0009*F[it]*0.3]
    cand=sorted(cand,key=lambda i:-F[i]/(1+(g.sep[i]/20)**2))[:7] if rival is None else [int(np.argmin(np.abs(g.sep.values-rival)))]
    for rad in rads:
        M=[]
        for S,L,N in LM:
            use=S.good&(np.hypot(S.xp-S.px[it],S.yp-S.py[it])<rad); n=N[:,use]-np.median(N[:,use],0); k=np.abs(n/(1.4826*np.median(np.abs(n),0)+1e-9)).max(1); n=n[k<max(6,3*np.median(k))]; C=np.cov(n[::2].T); C=(1-lam)*C+lam*np.diag(np.diag(C)); C[np.diag_indices_from(C)]+=0.02*np.median(np.diag(C)); W=np.linalg.cholesky(np.linalg.inv(C)).T; c=W@np.ones(len(C)); c/=np.sqrt(c@c); w=lambda X,W=W,c=c:(lambda Z:Z-np.outer(Z@c,c))(np.atleast_2d(X)@W.T); M.append((S,w(L[use])[0],w(n[1::2]),use,w))
        def Qi(S,use,w,i): return w(prf_eval(S.P,S.px[[i]],S.py[[i]],S.xp[use],S.yp[use]))[0]
        def solve(ms,i,data):
            A=np.array([np.concatenate([Qi(S,u,w,j) for S,L,N,u,w in ms]) for j in ((it,i) if i is not None else (it,))]); G=A@A.T; return np.linalg.solve(G,A@data),(data@data)-(A@data)@np.linalg.solve(G,A@data)
        print('L%02d radius %.1f px, sectors %s'%(no,rad,[m[0].s for m in M])); d=np.concatenate([m[1] for m in M]); nb=min(len(m[2]) for m in M)
        a0,c0=solve(M,None,d); e0=np.std([solve(M,None,np.concatenate([m[2][t] for m in M]))[0][0] for t in range(nb)]); print('   target alone: %.0f ppm (%.1f sigma) chi2 %.0f'%(a0[0]/F[it]*1e6,a0[0]/e0,c0))
        for i in cand:
            a,c=solve(M,i,d); nz=np.array([solve(M,i,np.concatenate([m[2][t] for m in M]))[0] for t in range(nb)]); e=nz.std(0); an=np.concatenate([Qi(S,u,w,i) for S,L,N,u,w in M]); alone=(an@d)/(an@an); c1=d@d-alone**2*(an@an)
            print('   with neighbour %.1f" (%.0f,%.0f) T%.1f: target %.0f ppm (%.1f s), neighbour loses %.1f%% (%.1f s), chi2 %.0f; neighbour alone chi2 %.0f needs %.1f%%'%(g.sep[i],(g.ra[i]-g.ra[it])*np.cos(np.radians(g.dec[it]))*3600,(g.dec[i]-g.dec[it])*3600,g['T'][i],a[0]/F[it]*1e6,a[0]/e[0],100*a[1]/F[i],a[1]/e[1],c,c1,100*alone/F[i]),flush=True)
        if len(cand) and rad==rads[-1]:
            i=cand[0]
            for m in M:
                a,c=solve([m],i,m[1]); nz=np.array([solve([m],i,m[2][t])[0] for t in range(len(m[2]))]); e=nz.std(0); _,ct=solve([m],None,m[1]); an=Qi(m[0],m[3],m[4],i); al=(an@m[1])/(an@an); print('      S%d: target %.0f ppm (%.1f s) neighbour %.1f%% (%.1f s) | chi2 target only %.1f, neighbour only %.1f'%(m[0].s,a[0]/F[it]*1e6,a[0]/e[0],100*a[1]/F[i],a[1]/e[1],ct,m[1]@m[1]-al**2*(an@an)))
if __name__=='__main__':
    for x in sys.argv[1].split(','):
        n,_,rv=x.partition(':'); two(int(n),rival=float(rv) if rv else None)
