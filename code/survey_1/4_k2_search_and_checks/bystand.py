# red dwarfs that were never K2 targets themselves but fall inside another target's pixel stamp
# step 1 (list): bystand.py list      step 2 (run): bystand.py run part nparts
import sys,os,glob,time,numpy as np,pandas as pd,concurrent.futures as cf,warnings; sys.path.insert(0,'/home/claude/marion/k2/code'); warnings.simplefilter('ignore')
from scipy.spatial import cKDTree
W='/home/claude/marion/k2/data/'; O='/home/claude/marion/k2/out/'
def vec(ra,de): ra,de=np.radians(ra),np.radians(de); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
def make_list(rad=26.,Gmax=18.4):
    import sample as SM
def run(part,npt):
    import k2lc as K,phot,k2pipe as G,srun
    s=pd.read_parquet(W+'bystanders.parquet').iloc[part::npt].reset_index(drop=True); tag=f'{part}of{npt}'; I=[];Q=[];done=set(); os.makedirs(W+'by',exist_ok=True)
    fI,fR=O+f'by_info_{tag}.pkl',O+f'by_sig_{tag}.pkl'
    if os.path.exists(fI): I=pd.read_pickle(fI).to_dict('records'); Q=pd.read_pickle(fR).to_dict('records'); done={(x['gaia'],x['camp']) for x in I}
    def get(i):
        x=s.iloc[i]
        if (x.source_id,x.camp) in done: return i,None
        return i,K.get(K.u_tp(int(x.epic),int(x.camp)))
    t0=tl=time.time(); jobs=list(range(len(s))); print('bystanders',len(jobs),'done',len(done),flush=True)
    def save():
        for d,f in((I,fI),(Q,fR)): pd.DataFrame(d).to_pickle(f+'.t'); os.replace(f+'.t',f)
    with cf.ThreadPoolExecutor(4) as ex:
        for b0 in range(0,len(jobs),16):
            for i,b in ex.map(get,jobs[b0:b0+16]):
                x=s.iloc[i]; key=dict(gaia=int(x.source_id),camp=int(x.camp),host=int(x.epic),G=float(x.G),R=float(x.R),M=float(x.M),sep=float(x.sep))
                if b is None: 
                    if (x.source_id,x.camp) not in done: I.append(dict(key,ok=0))
                    continue
                try:
                    d=phot.parse(b); r=phot.lightcurve(d,x.ra15,x.de15); del b
                    if r is None: I.append(dict(key,ok=-1)); continue
                    edge=min(r['cx'],r['cy'],d['nx']-1-r['cx'],d['ny']-1-r['cy']); best=None
                    for k in('opt','best','big'):
                        y,_=phot.decor(r,r['lc'][k][0]); c=r['cad']-r['cad'].min(); n=c.max()+1; F=np.zeros(n);O_=np.zeros(n,bool);T=np.full(n,np.nan); T[c]=r['t']; g=np.isfinite(y); F[c[g]]=y[g];O_[c[g]]=True; rc,a,w,inf=G.clean(F-np.median(F[O_]) if O_.any() else F,O_,0.6)
                        if rc==0 and (best is None or inf[0]<best[0]): best=(float(inf[0]),k,T,a,w,inf)
                    if best is None: I.append(dict(key,ok=-2)); continue
                    sg,k,T,a,w,inf=best; A=G.LCurve(T,a,w,float(x.R),float(x.M)); S15=(1.5*G.REARTH/x.R)**2/sg*np.sqrt(A.Tb*G.T14(1.,A.R1)*0.75/G.DT)
                    I.append(dict(key,ok=1,sig=sg,ap=k,edge=float(edge),off=float(np.hypot(r['cx']-r['px'],r['cy']-r['py'])),n=A.n,snr15=float(S15))); np.savez(W+f"by/{int(x.source_id)}_{int(x.camp)}.npz",T=T,r=a,w=w)
                    if S15<5: continue
                    for it in range(3):
                        g=G.ffa(A,pmax=min(42.,A.Tb/1.9),ngrp=2500); b1=None
                        for j in G.peaks(g[0],g[1],12,smin=5.2):
                            z=A.refine(g[1][j],g[2][j],float(g[3][j])); st=A.stats(z[1],z[2],z[3])
                            if st is None or st['ntr']<3: continue
                            st['sc']=srun.score(st); st.update(P=z[1],T0=z[2]+A.tref,dur=z[3])
                            if b1 is None or st['sc']>b1['sc']: b1=st
                        if b1 is None or b1['sc']<5.8: break
                        b1.update(it=it,sig=sg,ap=k,**key); Q.append(b1); A.mask(b1['P'],b1['T0']-A.tref,b1['dur'])
                        if b1['sc']<6.3: break
                except Exception as z: I.append(dict(key,ok=-9)); print(int(x.epic),type(z).__name__,z,flush=True)
            if time.time()-tl>90: tl=time.time(); save(); print(b0+16,len(jobs),'signals',len(Q),f'{time.time()-t0:.0f} s',flush=True)
    save(); print('DONE',len(I),len(Q),f'{time.time()-t0:.0f} s',flush=True)
if __name__=='__main__':
    if sys.argv[1]=='run': run(int(sys.argv[2]),int(sys.argv[3]))
