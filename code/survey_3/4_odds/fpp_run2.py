
# Marion Survey: false-planet odds with TRICERATOPS 1.1.0 (Giacalone et al. 2021; version of September 2026), run on our own folded dips
# usage: python fpp_run2.py <in.json> <out.json> <draws> <processes> <repeats>
import os
for v in ('NUMBA_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import sys,types,json,time,warnings,numpy as np
warnings.filterwarnings('ignore'); H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'tr110'))
import triceratops.likelihoods as lk, triceratops.funcs as fu
def load_ml():
    """the installed file as it is, except that one slow loop (two places) looks each star type up once instead of a million times; the numbers are the same"""
    f=os.path.join(H,'tr110','triceratops','marginal_likelihoods.py'); s=open(f).read()
    old=("    for i, (comp_Teff, comp_logg) in enumerate(\n            zip(rounded_Teffs_comp, rounded_loggs_comp)\n            ):\n        mask = (Teffs_at_Z == comp_Teff) & (loggs_at_Z == comp_logg)\n        u1s_comp[i], u2s_comp[i] = u1s_at_Z[mask].item(), u2s_at_Z[mask].item()\n")
    new=("    for _a in np.unique(rounded_Teffs_comp):\n        for _b in np.unique(rounded_loggs_comp[rounded_Teffs_comp == _a]):\n            mask = (Teffs_at_Z == _a) & (loggs_at_Z == _b)\n            _m = (rounded_Teffs_comp == _a) & (rounded_loggs_comp == _b)\n            u1s_comp[_m], u2s_comp[_m] = u1s_at_Z[mask].item(), u2s_at_Z[mask].item()\n")
    assert s.count(old)==2; s=s.replace(old,new); m=types.ModuleType('triceratops.marginal_likelihoods'); m.__package__='triceratops'; m.__file__=f; exec(compile(s,f,'exec'),m.__dict__); return m
ml=load_ml()
def pv(self):
    """the transit package has dropped the call that TRICERATOPS uses; this passes the same numbers to its present one"""
    def f(pvp=None,ldc=None,**kw):
        q=np.asarray(pvp,float); return np.atleast_2d(self.evaluate(q[:,0].copy(),np.asarray(ldc,float),q[:,1].copy(),q[:,2].copy(),q[:,3].copy(),q[:,4].copy(),q[:,5].copy(),q[:,6].copy()))
    return f
lk.tm.evaluate_pv=pv(lk.tm); lk.tm_sec.evaluate_pv=pv(lk.tm_sec)
def col(x,y):
    a,b=fu.mamajek_column(x),fu.mamajek_column(y); k=np.isfinite(a)&np.isfinite(b); a,b=a[k],b[k]; o=np.argsort(a); a,b=a[o],b[o]; k=np.concatenate(([True],np.diff(a)>1e-9)); return a[k],b[k]
def dwarfs(c):
    """color BP-RP -> temperature, mass, log g, with the program's own table of dwarf stars (Pecaut & Mamajek 2013)"""
    x,y=col('BpRp','Teff'); te=np.interp(c,x,y); ms=np.interp(te,*col('Teff','Msun')); rd=np.interp(te,*col('Teff','R_Rsun')); return te,ms,np.log10(6.674e-8*ms*1.989e33/(rd*6.957e10)**2)
def one(a):
    c,N,seed=a; t0=time.time(); np.random.seed(seed)
    t=np.array(c['h'],float)/24; f=1+np.array(c['d'],float)/100; s=float(np.median(c['e']))/100
    g=np.array(c['bg'],float); n=g[:,2].astype(int); mag=np.repeat(g[:,0],n); cl=np.repeat(g[:,1],n); ok=(mag>c['mag'])&(mag<21); mag,cl=mag[ok],cl[ok]; NB=len(mag)
    if NB>4000: i=np.random.choice(NB,4000,replace=False); mag,cl=mag[i],cl[i]
    te,ms,lg=dwarfs(cl); z=np.zeros(len(mag)); ml.trilegal_results=lambda u,T: (mag.copy(),ms.copy(),lg.copy(),te.copy(),z.copy(),mag.copy(),mag.copy(),mag.copy())
    A=(t,f,s,c['P'],c['M'],c['R'],c['Teff']); k=dict(N=N,parallel=True,mission='TESS' if c['tel'].startswith('TESS') else 'Kepler',exptime=float(c['exp_h'])/24,nsamples=9); L={}
    def put(nm,r):
        if isinstance(r,tuple): L[nm]=float(r[0]['lnZ']); L[nm+'x2P']=float(r[1]['lnZ'])
        else: L[nm]=float(r['lnZ'])
    rT=ml.lnZ_TTP(*A,0.,**k); put('TP',rT); put('EB',ml.lnZ_TEB(*A,0.,**k)); put('PTP',ml.lnZ_PTP(*A,0.,c['plx'],**k)); put('PEB',ml.lnZ_PEB(*A,0.,c['plx'],**k)); put('STP',ml.lnZ_STP(*A,0.,c['plx'],**k)); put('SEB',ml.lnZ_SEB(*A,0.,c['plx'],**k))
    m=(c['mag'],)*4
    if len(mag)>0:
        put('DTP',ml.lnZ_DTP(*A,0.,*m,'x',**k)); put('DEB',ml.lnZ_DEB(*A,0.,*m,'x',**k)); put('BTP',ml.lnZ_BTP(*A,*m,'x',**k)); put('BEB',ml.lnZ_BEB(*A,*m,'x',**k))
        for q in L:
            if q[0] in 'DB': L[q]+=np.log(NB/len(mag))      # the true number of stars, where only 4,000 of them were passed on
    return c['name'],seed,L,NB,NB/.1/3600**2*2.2**2,float(np.ravel(rT['R_p'])[0]),round(time.time()-t0,1)
if __name__=='__main__':
    import multiprocessing as mp
    J=json.load(open(sys.argv[1])); out=sys.argv[2]; N=int(float(sys.argv[3])); npr=int(sys.argv[4]); rep=int(sys.argv[5]); T=[(c,N,1000*r+i) for r in range(rep) for i,c in enumerate(J)]; R=[]; t0=time.time()
    with mp.Pool(npr) as p:
        for q in p.imap_unordered(one,T,chunksize=1):
            R.append(q)
            if len(R)%20==0 or len(R)==len(T): json.dump(R,open(out,'w')); print(len(R),'of',len(T),round(time.time()-t0),'s',flush=True)
