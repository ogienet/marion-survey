# search every K2 star. usage: srun.py mode part nparts [limit]   mode: real | inv | scr
#  real = as observed; inv = flattened flux upside down; scr = 4-day blocks of the flattened flux shuffled in time (kills real periods, keeps dips and red noise)
import sys,os,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2pipe as G
W='/home/claude/marion/k2/data/'; O='/home/claude/marion/k2/out/'
class Store:
    """cleaned campaigns, memory-mapped"""
    def __init__(s,cs):
        s.d={}
        for c in cs:
            for x in('','p'):
                p=W+f'cl/c{c:03d}{x}/'
                if os.path.exists(p+'done'): q={k:np.load(p+k+'.npy',mmap_mode='r') for k in('T','rE','wE','rS','wS')}; q['ix']={int(e):i for i,e in enumerate(np.load(p+'epic.npy'))}; s.d.setdefault(c,[]).append(q)
    def get(s,e,c,src):
        for q in s.d.get(c,[]):
            if e in q['ix']:
                i=q['ix'][e]; w=np.array(q['w'+src][i],'f4')
                if (w>0).sum()<300: return None
                return np.array(q['T'][i],'f8'),np.array(q['r'+src][i],'f4'),w
        return None
def score(st):
    n=st['ntr']
    return 0. if n<2 else min(st['S'],st['S1']*np.sqrt(n/(n-1.)))
def scramble(r,w,rng,L=4.0):
    n=len(r); b=int(round(L/G.DT)); k=int(np.ceil(n/b)); o=rng.permutation(k); idx=np.concatenate([np.arange(j*b,min((j+1)*b,n)) for j in o]); return r[idx],w[idx]
FAST=dict(ban=((0.4,2.0,10.),(2.0,8.0,19.6),(8.0,60.,29.42)),fd=(0.55,0.95))
def reach(A,rp=1.5,P=1.0):
    # expected S/N of an rp Earth-radius planet at period P, for this star and light curve
    d=0.75*float(G.T14(P,A.R1)); x=np.linspace(-0.1,0.1,401); from_=np.clip((0.5*(d+A.exp)-np.abs(x))/min(d,A.exp),0,1)*min(1.,d/A.exp); return float((rp*G.REARTH/A.R)**2*np.sqrt(A.den.sum()*np.trapezoid(from_**2,x)/P)/A.rn(d))
def star(st,e,cs,R,M,mode='real',rng=None,smin=5.5,npk=20,niter=4,pmin=0.4,pmax=42.,mintr=3):
    P={}
    for src in('E','S'):
        p=[]
        for c in cs:
            x=st.get(e,c,src)
            if x is None: continue
            t,r,w=x
            if mode=='inv': r=-r
            if mode=='scr': r,w=scramble(r,w,rng)
            p.append((c,t,r,w))
        P[src]=p
    prim='E' if len(P['E'])>=1 and len(P['E'])>=0.5*len(P['S']) else 'S'; oth='S' if prim=='E' else 'E'
    if not P[prim]: return None,[]
    mk=lambda p:G.LCurve(np.concatenate([x[1] for x in p]),np.concatenate([x[2] for x in p]),np.concatenate([x[3] for x in p]),R,M)
    A=mk(P[prim]); B=mk(P[oth]) if P[oth] else None; res=[]; sig=1/np.sqrt(np.median(A.w)); span=max(x[1][x[3]>0].max()-x[1][x[3]>0].min() for x in P[prim])
    info=dict(epic=e,camps='/'.join(str(x[0]) for x in P[prim]),src=prim,n=A.n,sig=sig,rn1=float(A.rv[2]),rn3=float(A.rv[6]),Tb=A.Tb,span=span,nclip=A.nclip,snr15=reach(A))
    if info['snr15']<6: return info,res
    for it in range(niter):
        g=G.ffa(A,pmin=pmin,pmax=min(pmax,span/1.9 if len(P[prim])==1 else pmax),ngrp=2500,**FAST); info.setdefault('top',float(g[0].max())); best=None; two=None
        for i in G.peaks(g[0],g[1],npk,smin=smin-0.9):
            b=A.refine(g[1][i],g[2][i],float(g[3][i])); x=A.stats(b[1],b[2],b[3])
            if x is None: continue
            x['sc']=score(x); x.update(P=b[1],T0=b[2]+A.tref,dur=b[3])
            if x['ntr']<mintr:
                if x['ntr']==2 and (two is None or x['S']>two['S']): two=x
                continue
            if best is None or x['sc']>best['sc']: best=x
        for x,kind in((best,'multi'),(two,'two') if it==0 else (None,'')):
            if x is None or (x['sc'] if kind=='multi' else x['S'])<smin: continue
            x.update(it=it,kind=kind,epic=e,camps=info['camps'],src=prim,sig=sig)
            if B is not None:
                o=(0,None)
                for d in np.arange(-1,1.01,0.5)*0.012:
                    y=B.stats(x['P'],x['T0']-B.tref+d,x['dur'])
                    if y and y['S']>o[0]: o=(y['S'],y)
                if o[1]: x.update(oS=o[1]['S'],odep=o[1]['depth'],ontr=o[1]['ntr'],onpos=o[1]['npos'],oS1=o[1]['S1'])
            res.append(x)
        if best is None or best['sc']<6.2: break
        A.mask(best['P'],best['T0']-A.tref,best['dur'])
        if (A.den>0).sum()<300: break
    return info,res
if __name__=='__main__':
    mode=sys.argv[1]; tag=os.environ.get('WHAT','all'); part,npt=int(sys.argv[2]),int(sys.argv[3]); lim=int(sys.argv[4]) if len(sys.argv)>4 else None
    s=pd.read_parquet(W+'sample_k2.parquet').set_index('epic'); c=pd.read_parquet(W+'sample_camp.parquet'); by=c.groupby('epic').camp.apply(lambda x:tuple(sorted(x)))
    cs=[int(x) for x in sorted(c.camp.unique()) if os.path.exists(W+f'cl/c{int(x):03d}/done')]; st=Store(cs); jobs=[]
    for k,v in by.groupby(by):
        k2=[x for x in k if x in cs]; multi=len(k2)>1
        if len(k2)<len(k) and not os.environ.get('PARTIAL'): continue
        if (os.environ.get('WHAT')=='single' and multi) or (os.environ.get('WHAT')=='multi' and not multi): continue
        if k2: jobs+=[(int(e),k2) for e in v.index]
    sens=((s.R**-2.0)*10**(-0.2*(s.Kp-15))).to_dict(); jobs.sort(key=lambda j:-sens.get(j[0],0)); jobs=jobs[part::npt]; jobs=jobs[:lim] if lim else jobs; fI=O+f'{mode}_{tag}_info_{part}of{npt}.pkl'; fR=O+f'{mode}_{tag}_sig_{part}of{npt}.pkl'; I=[];Q=[];done=set()
    if os.path.exists(fI): I=pd.read_pickle(fI).to_dict('records'); Q=pd.read_pickle(fR).to_dict('records'); done={x['epic'] for x in I}
    rng=np.random.default_rng(1234+part); t0=time.time(); tl=t0; print(mode,'stars',len(jobs),'done',len(done),'campaigns',cs,flush=True)
    def save():
        for d,f in((I,fI),(Q,fR)): pd.DataFrame(d).to_pickle(f+'.t'); os.replace(f+'.t',f)
    for n,(e,k) in enumerate(jobs):
        if e in done: continue
        try: i,r=star(st,e,k,float(s.R[e]),float(s.M[e]),mode,rng)
        except Exception as z: print(e,type(z).__name__,z,flush=True); continue
        if i is not None: I.append(i); Q+=r
        if time.time()-tl>90: tl=time.time(); save(); print(n+1,len(jobs),'signals',len(Q),f'{time.time()-t0:.0f} s',flush=True)
    save(); print('DONE',len(I),len(Q),f'{time.time()-t0:.0f} s',flush=True)
