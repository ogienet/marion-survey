# honest errors: whole fake transits are left out of the Gaussian-process training (exactly as the real ones are), for the centroid and for the depth
import sys,os,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,cen,cenall as A,loc,phot,gppld,k2lc as K
from tpfvet import tmpl; from scipy.linalg import cho_factor,cho_solve; EXP=0.0204335981; O=V.W+'out/blk/'; os.makedirs(O,exist_ok=True)
class Blk:
    """residuals of real transits (masked in training) and leave-block-out residuals of fake ones"""
    def __init__(s,g,kern,noise,scale):
        x=g.x; tr=np.where(g.train)[0]
        for it in range(3):
            M=kern(x[:6],tr,tr); M[np.diag_indices(len(tr))]+=noise; c=cho_factor(M,lower=True,check_finite=False,overwrite_a=True); a=cho_solve(c,g.y[tr],check_finite=False); r=np.exp(2*x[6])*a; sg=1.4826*np.median(np.abs(r-np.median(r)))
            if it<2: tr=tr[np.abs(r)<4.5*sg]
        s.Ki=cho_solve(c,np.eye(len(tr)),check_finite=False); s.a=a; s.tr=tr; s.t=g.t; s.sc=scale; n=len(g.t); s.pos=np.full(n,-1); s.pos[tr]=np.arange(len(tr)); te=np.setdiff1d(np.arange(n),tr); s.real=np.full(n,np.nan); s.real[te]=(g.y[te]-kern(x[:6],te,tr)@a)*scale; s.loo=np.full(n,np.nan); s.loo[tr]=a/np.diag(s.Ki)*scale; s.sig=1.4826*np.median(np.abs(s.loo[tr]))
    def fake(s,P,T0,du):
        """residual series at the cadences of a fake ephemeris, each event left out as a block; only cadences of the training set"""
        ph=(s.t-T0+P/2)%P-P/2; q=tmpl(ph,du); i=np.where((q>0)&(s.pos>=0))[0]; out=np.full(len(s.t),np.nan)
        if not len(i): return q,out
        cyc=np.round((s.t[i]-T0)/P)
        for c in np.unique(cyc): j=i[cyc==c]; b=s.pos[j]; out[j]=np.linalg.solve(s.Ki[np.ix_(b,b)],s.a[b])*s.sc
        return q,out
    def est(s,q,z,lo=-9,hi=4.5):
        w=(q>0)&np.isfinite(z)&(z>lo*s.sig)&(z<hi*s.sig); d=(q[w]**2).sum(); return ((q[w]*z[w]).sum(),d)
def build(e,c,x,ephs,rad=2.05):
    f=O+f'{e}_{c}.pkl'
    if os.path.exists(f): return pickle.load(open(f,'rb'))
    p=cen.prep(e,c,x); core=p['core']&(np.hypot(p['xx']-p['cx'],p['yy']-p['cy'])<rad); F=p['F'][:,core]; tot=F.sum(1); T=p['t']; msk=np.zeros(len(T),bool)
    for P,T0,du in ephs: msk|=np.abs((T-T0+P/2)%P-P/2)<0.5*du+0.5*EXP+0.002
    out=dict(epic=e,camp=c,ephs=ephs,A=A.cd(p['h1']),t=T,b={})
    for nm,y in(('x',(F*p['xx'][core]).sum(1)/tot),('y',(F*p['yy'][core]).sum(1)/tot)):
        g=cen.G2(T,y,p['M'],~msk); g.tune(); out['b'][nm]=Blk(g,g.k,np.exp(2*g.x[6])+1e-8,g.sc)
    G=gppld.GP(T,p['F'][:,p['core']&(p['im']>0.02*np.nanmax(p['im']))],~msk); G.tune(nsub=750,maxfev=130); out['b']['f']=Blk(G,G.kern,np.exp(2*G.x[6])+1e-10,1.); out['m']=dict(x=0,y=0); 
    # results that need the big matrices are made here, so that only small arrays are stored
    rng=np.random.default_rng(3); out['res']=[]
    for k,(P,T0,du) in enumerate(ephs):
        q=tmpl((T-T0+P/2)%P-P/2,du); R={n:b.est(q,b.real) for n,b in out['b'].items()}; N=[]; ph=rng.uniform(0,1,400)
        for f_ in ph:
            z={n:b.fake(P,T0+f_*P,du) for n,b in out['b'].items()}; N.append([b.est(*z[n]) for n,b in out['b'].items()])
        out['res'].append(dict(real=R,null=np.array(N),phase=ph))
    out['sig']={n:b.sig for n,b in out['b'].items()}; del out['b']; pickle.dump(out,open(f,'wb')); return out
def combine(e,k,camps,verbose=True):
    """all campaigns: depth with block errors, position of the source, share of fake transits with an offset as large"""
    D=[]; 
    for c in camps:
        o=pickle.load(open(O+f'{e}_{c}.pkl','rb')); r=o['res'][k]; full=r['real']['f'][1]
        if full<=0: continue
        d=-r['real']['f'][0]/full; nf=r['null'][:,2]; g=nf[:,1]>0.5*full; ed=np.std(-nf[g,0]/nf[g,1]*np.sqrt(nf[g,1]/full)); lo=1.4826*np.median(np.abs(nf[g,0]/nf[g,1]*np.sqrt(nf[g,1]/full)))
        X=np.array([r['real']['x'][0]/max(r['real']['x'][1],1e-9),r['real']['y'][0]/max(r['real']['y'][1],1e-9)]); nx=r['null'][:,0]; ny=r['null'][:,1]; g=(nx[:,1]>0.5*r['real']['x'][1])&(ny[:,1]>0.5*r['real']['y'][1]); Z=np.c_[nx[g,0]/nx[g,1]*np.sqrt(nx[g,1]/r['real']['x'][1]),ny[g,0]/ny[g,1]*np.sqrt(ny[g,1]/r['real']['y'][1])]; B=-o['A']; D.append(dict(c=c,d=d,ed=ed,mad=lo,s=B@X,Z=(B@Z.T).T))
    w=np.array([1/x['ed']**2 for x in D]); d=(w*[x['d'] for x in D]).sum()/w.sum(); ed=1/np.sqrt(w.sum()); W=np.zeros((2,2)); v=np.zeros(2); L=[]
    for x in D: u=np.clip(x['Z'],-6*np.median(np.abs(x['Z']),0)*1.48,6*np.median(np.abs(x['Z']),0)*1.48); C=np.cov(u.T)/d**2; I=np.linalg.inv(C); W+=I; v+=I@(x['s']/d); x['I']=I; L.append(f"C{x['c']}: depth {x['d']*1e6:.0f}+-{x['ed']*1e6:.0f} ({x['d']/x['ed']:.1f}), E {x['s'][0]/d:+.1f}+-{np.sqrt(C[0,0]):.1f} N {x['s'][1]/d:+.1f}+-{np.sqrt(C[1,1]):.1f}")
    p=np.linalg.solve(W,v); C=np.linalg.inv(W); chi=float(p@W@p); rng=np.random.default_rng(5); nul=[]
    for i in range(4000): v=sum(x['I']@(x['Z'][rng.integers(len(x['Z']))]/d) for x in D); q=np.linalg.solve(W,v); nul.append(q@W@q)
    fa=np.mean(np.array(nul)>=chi)
    if verbose: P=pickle.load(open(O+f"{e}_{camps[0]}.pkl",'rb'))['ephs'][k][0]; print(f"{e} P {P:.4f}: depth {d*1e6:.0f}+-{ed*1e6:.0f} ppm = {d/ed:.1f} sigma (block errors); source east {p[0]:+.2f}+-{np.sqrt(C[0,0]):.2f} north {p[1]:+.2f}+-{np.sqrt(C[1,1]):.2f} arcsec, chi2 {chi:.1f}, {fa*100:.0f}% of fake transits have an offset as large | "+'; '.join(L),flush=True)
    return dict(d=d,ed=ed,p=p,C=C,chi=chi,fa=fa,W=W)
if __name__=='__main__':
    S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic')
    for a in sys.argv[1:]:
        e=int(a); cs=sorted(int(f.split('_')[1][:-4]) for f in os.listdir(V.O) if f.startswith(f'{e}_')); ok=[]
        for c in cs:
            t0=time.time(); q=pickle.load(open(V.O+f'{e}_{c}.pkl','rb'))
            try: o=build(e,c,S.loc[e],q['ephs']); ok.append(c); print(e,c,f"{time.time()-t0:.0f} s",flush=True)
            except Exception as z: print(e,c,type(z).__name__,z,flush=True)
        for k in range(len(q['ephs'])): combine(e,k,ok)
    print('BLKDONE',flush=True)
