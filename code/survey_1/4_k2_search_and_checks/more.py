# weaker signals: search my own photometry (independent of EVEREST) and EVEREST after removing the known signals; keep what both show
import sys,pickle,os,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); sys.path.insert(0,'/home/claude/marion/k2/pkg'); import top,vetpix as V,k2search as K; EXP=0.0204335981
S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic'); L=[l.split() for l in open(V.W+'data/groups.txt') if l.strip()]
def ph(t,p): return np.abs((t-p['T0']+p['P']/2)%p['P']-p['P']/2)
for a in sys.argv[1:]:
    e=int(a); sig=top.signals(e,[float(l[2]) for l in L if int(l[1])==e]); kind,E,Sf=top.data().get(e); cs=sorted(int(f.split('_')[1][:-4]) for f in os.listdir(V.O) if f.startswith(f'{e}_')); own=[]
    for c in cs:
        o=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); z=o['z']['all'].astype('f8'); s=1.4826*np.nanmedian(np.abs(z[o['used']['all']])); w=np.where(np.isfinite(z)&(z<4*s)&(z>-6*s),1/s**2,0.); own.append((c,o['t'],np.nan_to_num(z),w))
    def cut(X): 
        r=[]
        for c,t,y,w in X:
            w=w.copy()
            for p in sig: w[ph(t,p)<0.65*p['dur']+0.6*EXP]=0
            r.append((c,t,y,w))
        return r
    A,B=cut(own),cut(E); st=S.loc[e]
    for nm,X,Y in(('own first, EVEREST second',A,B),('EVEREST first, own second',B,A)):
        info,res=K.star(X,Y,float(st.R),float(st.M),'k2',pmax=42.,niter=6); print(e,nm,'| '+' ; '.join(f"P {r['P']:.4f} S {r['S']:.1f} sc {r['sc']:.1f} other {r['oS']:.1f} ntr {r['ntr']} uniq {r['S3']:.1f}/{r['Sup']:.1f} per {r['per']}" for r in sorted(res,key=lambda r:-r['S'])[:7]),flush=True)
