# original Kepler field: fetch, clean, save and search (as observed and upside down). usage: kepall.py part nparts
import sys,os,time,numpy as np,pandas as pd,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G,keplc as KL,srun
W='/home/claude/marion/k2/data/'; O='/home/claude/marion/k2/out/'; os.makedirs(W+'kep',exist_ok=True)
def series(T,F,wt,R,M): return G.LCurve(T,F,wt,R,M)
def hunt(T,F,wt,R,M,e,pmax,smin=5.8,niter=5,npk=14):
    A=G.LCurve(T,F,wt,R,M); sig=1/np.sqrt(np.median(A.w)); res=[]; top=0
    for it in range(niter):
        g=G.ffa(A,pmax=pmax); top=max(top,float(g[0].max())); best=None
        for i in G.peaks(g[0],g[1],npk,smin=smin-0.6):
            b=A.refine(g[1][i],g[2][i],float(g[3][i])); x=A.stats(b[1],b[2],b[3])
            if x is None or x['ntr']<3: continue
            x['sc']=srun.score(x); x.update(P=b[1],T0=b[2]+A.tref,dur=b[3])
            if best is None or x['sc']>best['sc']: best=x
        if best is None or best['sc']<smin: break
        best.update(it=it,epic=e,sig=sig); res.append(best); A.mask(best['P'],best['T0']-A.tref,best['dur'])
        if best['sc']<6.3: break
    return dict(epic=e,n=A.n,sig=sig,rn1=float(A.rv[2]),rn3=float(A.rv[6]),Tb=A.Tb,top=top),res
if __name__=='__main__':
    part,npt=int(sys.argv[1]),int(sys.argv[2]); s=pd.read_parquet(W+'sample_kep.parquet').set_index('epic'); ids=list(s.index)[part::npt]; tag=f'{part}of{npt}'; I=[];Q=[];II=[];QI=[]; fs={'kep_info_':I,'kep_sig_':Q,'kepinv_info_':II,'kepinv_sig_':QI}; done=set()
    if os.path.exists(O+f'kep_info_{tag}.pkl'):
        for k,v in fs.items(): v+=pd.read_pickle(O+k+tag+'.pkl').to_dict('records')
        done={x['epic'] for x in I}
    def save():
        for k,v in fs.items(): pd.DataFrame(v).to_pickle(O+k+tag+'.t'); os.replace(O+k+tag+'.t',O+k+tag+'.pkl')
    t0=tl=time.time(); print('kepler stars',len(ids),'done',len(done),flush=True)
    with cf.ThreadPoolExecutor(8) as ex:
        for n,e in enumerate(ids):
            if e in done: continue
            R,M=float(s.R[e]),float(s.M[e]); f=W+f'kep/{int(e):09d}.npz'
            try:
                if os.path.exists(f): z=np.load(f); T,F,wt=z['T'],z['F'],z['W']
                else:
                    q=KL.star(e,ex); a,b,c,inf=KL.prep(q,R,M)
                    if not a: I.append(dict(epic=e,n=0)); II.append(dict(epic=e,n=0)); continue
                    T,F,wt=np.concatenate(a),np.concatenate(b),np.concatenate(c); g=wt>0; T,F,wt=T[g],F[g].astype('f4'),wt[g].astype('f4'); np.savez(f,T=T,F=F,W=wt,inf=np.array([x[:4] for x in inf],'f4'),q=np.array([(x['quarter'],x['chan'],x['crowd'],x['flfr']) for x in q],'f4'))
                if len(T)<1500: I.append(dict(epic=e,n=len(T))); II.append(dict(epic=e,n=len(T))); continue
                i,r=hunt(T,F,wt,R,M,e,60.); I.append(i); Q+=r; i,r=hunt(T,-F,wt,R,M,e,60.,niter=2); II.append(i); QI+=r
            except Exception as x: print(e,type(x).__name__,x,flush=True); continue
            if time.time()-tl>90: tl=time.time(); save(); print(n+1,len(ids),'signals',len(Q),'inverted',len(QI),f'{time.time()-t0:.0f} s',flush=True)
    save(); print('DONE',len(I),len(Q),len(QI),f'{time.time()-t0:.0f} s',flush=True)
