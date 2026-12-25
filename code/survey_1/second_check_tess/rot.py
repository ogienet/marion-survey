# line 49 type of test: is the dip a leftover of the star's own rotation? more harmonics, time-variable amplitude, and the same measurement at every rotation minimum
import sys; from run import *; import lib
def desrot(S,cl,f0,nh,kn=0.7,nseg=4):
    m=np.ones(len(S.t),bool)
    for (P,t0,d) in cl: m&=np.abs((S.t-t0+P/2)%P-P/2)>d/48.*1.25+S.exp/2+0.004
    A=[bsp(S.t,kn),np.c_[zs(S.jx),zs(S.jy),zs(S.b)]]; amp=bsp(S.t,(S.t[-1]-S.t[0])/nseg); 
    for h in range(1,nh+1):
        u=2*np.pi*f0*h*S.t; k=amp if h<=2 else np.c_[np.ones(len(S.t)),(S.t-S.t.mean())/10]; A+=[k*np.sin(u)[:,None],k*np.cos(u)[:,None]]
    S.A=np.hstack(A); S.K=S.A.shape[1]; S.maskc=m; S.freqs=[(f0,0)]*0; return S
def go(no,nhs=(2,4,6,8),secs=None):
    r=LIST[LIST.no==no].iloc[0]; tic=int(r.tic); P,tz,dur=float(r.period_d),float(r.t0_btjd),float(r.dur_h); g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); PK=json.load(open(B+'picks.json')); cl=[(P,tz,dur)]
    raw=[]
    for s in secs or PK[str(tic)]:
        if not os.path.exists(B+'cut/%d_s%04d.npz'%(tic,s)): continue
        S=load(tic,s,g,r)
        if not 0.6<S.scale<1.6: continue
        S=clean(S,cl); S=design(S,0.7,cl,1); f0=S.freqs[0][0] if S.freqs else None
        if f0:   # sharpen the frequency with 3 harmonics
            ff=np.linspace(f0-.02,f0+.02,41); y=S.f3-np.median(S.f3); A2=bsp(S.t,3.0); v=[]
            for f in ff: X=np.c_[A2]+0; X=np.c_[X,np.array([w(2*np.pi*f*h*S.t) for h in (1,2,3) for w in (np.sin,np.cos)]).T]; c=np.linalg.lstsq(X[S.maskc],y[S.maskc],rcond=None)[0]; v.append(((y-X@c)[S.maskc]**2).sum())
            f0=ff[int(np.argmin(v))]
        raw.append((S,f0)); print('S%d rotation f=%.4f/d P=%.5f d; claimed P/P_rot = %.3f'%(s,f0 or 0,1/f0 if f0 else 0,P*(f0 or 0)))
    f0=np.median([f for _,f in raw if f])
    for nh in nhs:
        Ss=[desrot(S,cl,f if f else f0,nh) for S,f in raw]
        for S in Ss: prep(S,'f3'); s3=S.sig; prep(S,'f1'); S.best='f3' if s3<S.sig else 'f1'; prep(S,S.best); S.own=in_clock(S.t,P,tz,dur,0.02+S.exp/2)
        c=clock(Ss,P,tz,dur)
        for S in Ss: prep(S,S.best,S.own)
        ph=np.arange(0.08,P-0.08,0.01); z=np.array([(lambda q:(q[0],q[1]) if q else (np.nan,np.nan))(clock(Ss,P,tz+p,dur)) for p in ph]); zz=z[:,0]/z[:,1]; sc=max(1,1.4826*np.nanmedian(np.abs(zz-np.nanmedian(zz))))
        pr=1/f0; mins=[zz[np.argmin(np.abs(ph-k*pr))]/sc for k in range(1,int(round(P/pr)))]
        print('  harmonics %d: depth %.0f +- %.0f ppm = %.1f sigma (red %.2f), deepest other %.1f; at the other rotation minima: %s'%(nh,c[0]*1e6,c[1]*sc*1e6,c[0]/c[1]/sc,sc,np.nanmax(zz)/sc,np.round(mins,1)),flush=True)
if __name__=='__main__':
    for a in sys.argv[1].split(','): go(int(a))
