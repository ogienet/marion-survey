# drop in brightness at mid-transit (30 min exposures) of every single dip, measured with the fitted transit shape (free height), own photometry; written next to the other files
import sys,json,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import fit as F,fit2,top; W='/home/claude/marion/k2/'
L=[l.split() for l in open(W+'data/groups.txt') if l.strip()]
def run(e,k):
    try: sig=json.load(open(W+f'out/top/{e}_info.json'))['signals']
    except Exception: sig=top.signals(e,[float(l[2]) for l in L if int(l[1])==e])
    v=json.load(open(W+f'out/top/{e}_{k}_own_fit.json')); b=v['best']; t,r,w,c=fit2.data(e,k-1,'own',sig); P,T0=v['P'][0],v['T0_bjd'][0]-2454833; kk=v['k'][0]; m=F.model(t,P,T0,kk,v['b'][0],v['rho'][0],2*np.sqrt(b[5])*b[6],np.sqrt(b[5])*(1-2*b[6]))-1; cy=np.round((t-T0)/P).astype(int); ph=np.abs(t-T0-cy*P); out=[]
    for n in np.unique(cy[ph<.1]):
        g=(cy==n)&(m<-1e-6)&(r*np.sqrt(w)<4.5); 
        if g.sum() and (m[g]**2*w[g]).sum()>0: a=(r[g]*m[g]*w[g]).sum()/(m[g]**2*w[g]).sum(); s=1/np.sqrt((m[g]**2*w[g]).sum()); H=np.abs(m).max(); out.append(dict(epic=e,P=round(P,5),campaign=int(c[g][0]),bjd=round(T0+n*P+2454833,3),depth_ppm=round(a*H*1e6),err_ppm=round(s*H*1e6),points=int(g.sum())))
    d=pd.DataFrame(out); d=d[d.err_ppm<2.5*d.err_ppm.median()]; d.to_csv(W+f'out/top/{e}_{k}_single_depths.csv',index=False); wt=1/d.err_ppm**2; av=(wt*d.depth_ppm).sum()/wt.sum(); print(e,'P',round(P,4),'mean',round(av),'chi2',round(float((wt*(d.depth_ppm-av)**2).sum()),1),'for',len(d)-1,'|','; '.join(f"C{q.campaign} {q.bjd-2450000:.2f}: {q.depth_ppm}+-{q.err_ppm}" for q in d.itertuples()),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: e,k=a.split(':'); run(int(e),int(k))
