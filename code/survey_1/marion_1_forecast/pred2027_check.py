# checks the 2027 predictions of the Wisdom-Holman integrator with REBOUND (IAS15); k,h there are e cos, e sin of the pericentre angle from the line of sight, so they turn by 90 degrees here
import sys,os; sys.path.insert(0,'/home/claude/skeptic/ttv'); os.chdir('/home/claude/skeptic/ttv')
from direct import *
import pickle, numpy as np
src=open('/home/claude/marion/m1/reb.py').read().split("for lab,q in")[0]
src=src.replace("n=np.arange(len(T)); c=np.polyfit(n,T,1); out.append((T-np.polyval(c,n))*1440)","out.append(T)"); ns={}; exec(src,ns)
res=pickle.load(open(OUT+'res_1_B_opt_v2.pkl','rb')); D=Data(res); M=Direct(D); D.tmax=4772.
z=np.load(OUT+'direct_s1_Bv2_se02.npz'); k=len(z['X'])//2; Y=z['X'][k:].reshape(-1,10); C=z['C'][k:].ravel(); h=np.exp(Y[:,1])>6.9
for lab,g in (('lighter',~h),('heavier',h)):
    y=Y[g][np.argmin(C[g])]; a,b=M.times(y); print(lab,'chi2 %.1f'%C[g].min(),'masses',np.exp(y[:2]).round(2))
    rb,rc=ns['run'](D.M,np.exp(y[0]),np.exp(y[1]),M.Pb+y[6]*1e-3,M.Tb0+y[7]*1e-3,-y[3],y[2],M.Pc+y[8]*1e-3,M.Tc0+y[9]*1e-3,-y[5],y[4],D.tref,4772.)
    for p,w,r in (('b',a,rb),('c',b,rc)):
        P,T0=D.pl[p][:2]; w=w[w>D.tref+3]; r=np.array(r); d=np.array([1440*(r[np.argmin(abs(r-t))]-t) for t in w]); g2=(w>4570)&(w<4640); print('  ',p,'second integrator minus first: max %.2f min'%np.abs(d).max(),'| Jul 2 to Sep 10, 2027: O-C from list clock %.0f to %.0f min'%(((w-T0-np.round((w-T0)/P)*P)*1440)[g2].min(),((w-T0-np.round((w-T0)/P)*P)*1440)[g2].max()))
