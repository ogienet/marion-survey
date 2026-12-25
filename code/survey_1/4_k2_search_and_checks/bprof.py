# profile likelihood in impact parameter for one signal: is the fitted shape really the best one?
import sys,json,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import fit2 as F2,fit as F; from scipy.optimize import minimize_scalar; W=F2.W
def prof(e,k,src='own',u=(.35,.25)):
    i=json.load(open(W+f'out/top/{e}_info.json')); sig=i['signals']; st=i['star']; t,r,w,c=F2.data(e,k,src,sig); s=sig[k]; v=json.load(open(W+f'out/top/{e}_{k+1}_{src}_fit.json')); P=v['P'][0]; T0=v['T0_bjd'][0]-2454833; ph=(t-T0+P/2)%P-P/2; g=np.abs(ph)<.11; t,r,w=t[g],r[g],w[g]; sg=1/np.sqrt(w); g=(r<3*sg)&(r>-3*max(s['depth'],.007)); t,r,sg=t[g],r[g],sg[g]; rho=st['M']/st['R']**3; sc=max(1.,1.4826*np.median(np.abs(r[np.abs((t-T0+P/2)%P-P/2)>.05]/sg[np.abs((t-T0+P/2)%P-P/2)>.05]))); out=[]
    for f in (1.,.85,1.15):
        for b in (0.,.3,.5,.6,.7,.8,.85,.9,.95,1.,1.05):
            h=lambda lk:np.sum(np.minimum(((r-F.model(t,P,T0,np.exp(lk),b,rho*f,*u)+1)/sg/sc)**2,20.)); lo=np.log(max(.01,b-1+.002)) if b>=.99 else np.log(.01); o=minimize_scalar(h,bounds=(lo,np.log(.45)),method='bounded'); out.append((f,b,o.fun,np.exp(o.x)))
    m=min(x[2] for x in out); print(e,'P',round(P,5),src,'chi2 above the best | '+' ; '.join(f"rho x{f} b {b}: {x-m:.1f} (k {kk:.3f}, {kk*st['R']/.0091577:.2f} Re)" for f,b,x,kk in out if x-m<12),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: e,k=a.split(':'); [prof(int(e),int(k),s) for s in('own','everest')]
