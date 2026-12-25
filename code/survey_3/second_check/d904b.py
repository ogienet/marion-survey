"""line 904: do the curves share their noise (then it is in the star or the camera), and how strong are the claimed pairs against all pairs of the same spacing and against all pairs of any spacing"""
from twod import *
e,c=212087708,16; ts=[3268.360,3313.315]; C,Q,own,S,E=curves(e,c,ts=TIMES[904])
grid=np.arange(3262.6,3341.9,.005)
for H in (3.0,4.2,5.0):
    V={}
    for nm in C:
        l=C[nm](H); z,s,ok=strength(l,TIMES[904]); d=np.where(ok,-l.N/np.maximum(l.D,1e-9),np.nan); V[nm]=np.interp(grid,l.tc,d); V[nm][np.interp(grid,l.tc,ok.astype(float))<.99]=np.nan
    K=list(V); m=np.all([np.isfinite(V[k]) for k in K],0); print(f'{H} h: scatter ppm '+' '.join(f'{k} {np.nanstd(V[k][m])*1e6:.0f}' for k in K)+' ; correlation '+' '.join(f'{a}-{b} {np.corrcoef(V[a][m],V[b][m])[0,1]:.2f}' for i,a in enumerate(K) for b in K[i+1:]))
    # best mean of PLD, K2SFF, EVEREST with weights from the covariance (sum of weights 1)
    kk=['PLD','K2SFF','EVEREST']; X=np.array([V[k][m] for k in kk]); far=np.all([np.abs(grid[m]-t)>.3 for t in ts],0); Cv=np.cov(X[:,far]); w=np.linalg.solve(Cv,np.ones(3)); w/=w.sum(); y=np.full(len(grid),np.nan); y[m]=w@X; sd=np.nanstd(y[m][far]); print('   weights '+' '.join(f'{a} {b:.2f}' for a,b in zip(kk,w))+f'; scatter of the mean {sd*1e6:.0f} ppm')
    v=[]
    for t in ts: j=np.abs(grid-t)<.06; i=np.nanargmax(np.where(j,y,np.nan)); v.append((grid[i],y[i],y[i]/sd))
    pk=peaks(y/sd,grid,1,2.5,.35); up=peaks(y/sd,grid,-1,2.5,.35); print('   dips '+' | '.join(f'{a:.3f}: {b*1e6:.0f} ppm ({z:.1f}s)' for a,b,z in v)+f'; other dips as strong as the weaker one {sum(1 for a in pk if a[1]>=v[1][2] and min(abs(a[0]-t) for t in ts)>.1)}, brightenings {sum(1 for a in up if a[1]>=v[1][2])}; strongest dips '+' '.join(f'{a:.2f}:{b:.1f}' for a,b in pk[:8])+' ; brightenings '+' '.join(f'{a:.2f}:{b:.1f}' for a,b in up[:6]))
    # pairs: every pair of times separated by 20-60 d with both dips; how many pairs of peaks have both >= weaker and sum >= sum
    P_=[a for a in pk]; n=0; s0=np.hypot(v[0][2],v[1][2])
    for i,a in enumerate(P_):
        for b in P_[i+1:]:
            if abs(a[0]-b[0])>20 and np.hypot(a[1],b[1])>=s0 and min(a[1],b[1])>=min(v[0][2],v[1][2]): n+=1
    d=len(grid); k=int(round((v[1][0]-v[0][0])/.005)); s2=np.hypot(np.maximum(y[:-k]/sd,0),np.maximum(y[k:]/sd,0)); mn=np.minimum(y[:-k],y[k:])/sd; q=np.isfinite(s2); print(f'   pairs of dips at least 20 d apart that are as strong as this pair (both at least the weaker, sum at least the sum): {n}; the same spacing at other start times: best smaller dip {np.nanmax(np.where(np.abs(grid[:-k]-v[0][0])>.2,mn,np.nan)):.1f} sigma against {min(v[0][2],v[1][2]):.1f}')
