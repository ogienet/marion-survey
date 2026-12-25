"""line 101: shape of the dip, second dip half a period later, wave with the orbit (best-weight curve, slow trend only)"""
import run_sig as rs
from run_sig import *
import place2, io, contextlib
e=236647192; r=LIST[LIST.no==101].iloc[0]; P,T0=r.period_d,r.t0_bkjd; ch=CH[str(e)]
with contextlib.redirect_stdout(io.StringIO()): ret=place2.run(e,keep=False,nn=60)
W=ret[101][1]; S=[sff_campaign(e,c,ch[str(c)]) for c in (111,112)]
for lab,qs in (('own',W),('K2SFF',S)):
    PH=[];Y=[]
    for q in qs:
        # trend slow (3 d) + roll + free phase bins of the orbit, solved together
        ph=((q.t-T0)/P)%1.0; nb=48; B_=np.zeros((len(q.t),nb)); B_[np.arange(len(q.t)),(ph*nb).astype(int)]=1; B_=B_[:,1:]
        A=design(q.t,3.0,q.s,q.b,3.0,5) if lab=='own' else spline_basis(q.t,3.0); X=np.hstack([A,B_]); g=q.good; M=X[g].T@X[g]; M[np.diag_indices_from(M)]+=1e-9*np.trace(M)/len(M); k=np.linalg.solve(M,X[g].T@q.y[g]); res=q.y-X@k; g=g&(np.abs(res)<5*1.4826*np.median(np.abs(res[g]))); M=X[g].T@X[g]; M[np.diag_indices_from(M)]+=1e-9*np.trace(M)/len(M); k=np.linalg.solve(M,X[g].T@q.y[g]); sg=np.std((q.y-X@k)[g]); f=np.r_[0,k[-(nb-1):]]; er=sg/np.sqrt(np.bincount((ph[g]*nb).astype(int),minlength=nb)); PH.append(f-np.median(f)); Y.append(er)
    w=[1/y**2 for y in Y]; f=sum(p*a for p,a in zip(PH,w))/sum(w); er=1/np.sqrt(sum(w)); f-=np.median(f)
    print(lab,'folded light (ppm) in 48 phase bins of %.2f h, error about %.0f ppm:'%(P*24/48,np.median(er)*1e6)); print(' '.join('%.0f'%(x*1e6) for x in f))
    x=(np.arange(48)+.5)/48; x=np.where(x>0.5,x-1,x)
    from scipy.optimize import curve_fit
    def mod(x,c,a1,b1,a2,b2,d1,w1,d2,w2): tri=lambda u,w: np.clip(1-np.abs(u)/w,0,None); u2=(x%1)-0.5; return c+a1*np.cos(2*np.pi*x)+b1*np.sin(2*np.pi*x)+a2*np.cos(4*np.pi*x)+b2*np.sin(4*np.pi*x)-d1*tri(x,w1)-d2*tri(u2,w2)
    try:
        p,cv=curve_fit(mod,x,f*1e6,p0=[0,0,0,-40,0,300,0.07,80,0.07],sigma=er*1e6,bounds=([-500]*5+[0,0.02,0,0.02],[500]*5+[2000,0.2,1000,0.2])); s=np.sqrt(np.diag(cv)); print('V dip %.0f+-%.0f ppm, full length %.1f+-%.1f h; second dip %.0f+-%.0f ppm, full length %.1f h; wave at half the period: cos %.0f+-%.0f sin %.0f+-%.0f; at the period: cos %.0f+-%.0f sin %.0f+-%.0f'%(p[5],s[5],2*p[6]*P*24,2*s[6]*P*24,p[7],s[7],2*p[8]*P*24,p[3],s[3],p[4],s[4],p[1],s[1],p[2],s[2]))
    except Exception as ex: print('fit',ex)
# longest possible transit over the red dwarf: M=R=0.5 (G 12.65, parallax 18.67 mas -> M_G 9.0)
a=(0.5**(1/3))*(P/365.25)**(2/3)*215.03; print('longest central transit over a 0.5 Rsun, 0.5 Msun star at this period: %.2f h'%(P*24/np.pi*0.5/a))
