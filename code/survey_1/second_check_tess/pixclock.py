# pixel-weighted depth at the claimed clock against many other clocks (weights from one half of the clocks, test on the other half and on the claimed one)
import sys; from loc import *
def go(no,secs=None,NB=400,lam=0.35,rad=3.6,knots=0.7):
    r,g,P,tz,dur,Ss=prepare(no,secs,knots=knots); E=clock(Ss,P,tz,dur)[2]; it=Ss[0].it; rng=np.random.default_rng(21); gap=0.03+dur/24+0.02; sh=np.sort(rng.uniform(gap,P-gap,NB)); F=10**(-0.4*(g['T'].values[it]-20.44))
    num=np.zeros(NB+1); den=np.zeros(NB+1); 
    for S in Ss:
        use=S.good&(np.hypot(S.xp-S.px[it],S.yp-S.py[it])<rad); L=lossmaps(S,P,np.r_[tz,tz+sh],dur,S.oth|S.own); L0=lossmaps(S,P,[tz],dur,S.oth)[0]; L[0]=L0
        ok=np.array([x is not None for x in L]); 
        if ok[1:].sum()<60: continue
        X=np.array([x[use] if x is not None else np.zeros(use.sum()) for x in L]); med=np.median(X[1:][ok[1:]],0); X=X-med; tr=np.where(ok)[0]; tr=tr[tr>0]
        # two folds by blocks of phase so that weights and test never share a clock
        fold=(np.floor(np.r_[0,sh]/0.5).astype(int))%2
        for f in (0,1):
            t=tr[fold[tr]!=f]; z=X[t]; k=np.abs(z/(1.4826*np.median(np.abs(z),0)+1e-9)).max(1); z=z[k<max(6,3*np.median(k))]; C=np.cov(z.T); C=(1-lam)*C+lam*np.diag(np.diag(C)); C[np.diag_indices_from(C)]+=0.02*np.median(np.diag(C)); Ci=np.linalg.inv(C); p=S.Pt[use]; o=np.ones(len(p)); A=np.c_[p,o]; G=np.linalg.inv(A.T@Ci@A); w=(G@A.T@Ci)[0]; v=1/G[0,0]
            for j in np.where(ok&(fold==f))[0]:
                if j==0: continue
                q=np.clip(w@X[j],-6/np.sqrt(v),6/np.sqrt(v)); num[j]+=v*q; den[j]+=v
            if ok[0]: q=w@X[0]; num[0]+=v*q/2; den[0]+=v/2
    d=num/np.where(den>0,den,np.nan)/F*1e6; s=d*np.sqrt(den); g_=den[1:]>0.5*den[0]; z=s[1:][g_]; sc=np.std(z); print('L%02d pixel-weighted: depth %.0f ppm, %.1f sigma (scale %.2f), other clocks: std %.0f ppm, max %.1f sigma, N=%d (>=4 sigma: %d)'%(no,d[0],s[0]/sc,sc,np.std(d[1:][g_]),z.max()/sc,g_.sum(),(z/sc>=4).sum()),flush=True); return d,s
if __name__=='__main__':
    PA=json.load(open(B+'picks_all.json'))
    for a in sys.argv[1].split(','):
        no=int(a); tic=str(int(LIST[LIST.no==no].tic.iloc[0]))
        for kn in ([0.7,0.45,1.2] if len(sys.argv)>2 else [0.7]): go(no,PA.get(tic),knots=kn)
