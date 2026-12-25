"""list D: trapezoid with free centre, length, ingress and depth for each dip in each curve; ranges where chi2 (calibrated) rises by 1; difference of the two dips"""
from twod import *
def fit(l,t0,sz,w=.2):
    R_=[]
    for T in np.arange(1.5,11.01,.25)/24:
        for f in np.arange(0,1.01,.1):
            for tc in np.arange(t0-w,t0+w+1e-9,.0068):
                m=np.abs(l.t-tc)<T/2+.05
                if m.sum()<3: continue
                X=np.zeros(len(l.t)); X[m]=trapz(l.t[m],tc,T,f); d,z=tfit(l,X)
                if np.isfinite(d) and z>0: R_.append((z/sz,T*24,f,tc,d))
    A=np.array(R_); i=int(np.argmax(A[:,0])); b=A[i]; ok=b[0]**2-A[:,0]**2<1.0; er=abs(b[4]/b[0]); w50=A[:,1]*(1+A[:,2])/2; area=A[:,4]*w50; r=lambda x:(float(x[ok].min()),float(x[ok].max()))
    return dict(z=b[0],T=b[1],Tr=r(A[:,1]),f=b[2],fr=r(A[:,2]),tc=b[3],tcr=r(A[:,3]),d=b[4],dr=(r(A[:,4])[0]-0,r(A[:,4])[1]),ed=er,w50=w50[i],w50r=r(w50))
if __name__=='__main__':
    OUT={}
    for a in sys.argv[1:]:
        no=int(a.split(':')[0]); e,cl=EP[no]; ts=TIMES[no]
        if ':' in a: ts=[float(x) for x in a.split(':')[1].split(',')]; cl=[cl[0]]*len(ts)
        for nm in ('PLD','roll','K2SFF','EVEREST'):
            v=[]
            for c in sorted(set(cl)):
                tt=[t for t,x in zip(ts,cl) if x==c]; C,Q,own,S,E=curves(e,c,ts=tt); l=C[nm](4.2); z,sz,ok=strength(l,tt)
                for t in tt: v.append(fit(l,t,sz))
            OUT[no,nm]=v; print(f"#{no} {nm:7s} "+' | '.join(f"centre {x['tc']:.3f} ({x['tcr'][0]:.3f}-{x['tcr'][1]:.3f}) first to last contact {x['T']:.2f} h ({x['Tr'][0]:.2f}-{x['Tr'][1]:.2f}), half depth width {x['w50']:.2f} ({x['w50r'][0]:.2f}-{x['w50r'][1]:.2f}), depth {x['d']*1e6:.0f}+-{x['ed']*1e6:.0f} ({x['dr'][0]*1e6:.0f}-{x['dr'][1]*1e6:.0f}) flat {x['f']:.1f} z {x['z']:.1f}" for x in v),flush=True)
    old=pickle.load(open(B+'out/fitd.pkl','rb')) if os.path.exists(B+'out/fitd.pkl') else {}; old.update(OUT); pickle.dump(old,open(B+'out/fitd.pkl','wb'))
