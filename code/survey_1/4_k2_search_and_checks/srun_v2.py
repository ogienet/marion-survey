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
    """S/N that does not lean on one event, cut down when the events disagree with each other"""
    n=st['ntr']
    return 0. if n<2 else min(st['S'],st['S1']*np.sqrt(n/(n-1.)))/np.sqrt(max(1.,st['chf']/1.6))
def uniq(A,P,T0,du):
    """fold at P: strongest dip and strongest bump anywhere else in phase (Kepler robovetter style)"""
    n=int(np.clip(np.ceil(P/max(du+A.exp,0.02)*2.5),12,1500)); Tg=np.ascontiguousarray(T0+np.arange(n)*P/n); o=np.zeros(n,'f4'); G.L.refine(A.n,G.P_(A.t,G.dp),G.P_(A.num,G.fp),G.P_(A.den,G.fp),1,G.P_(np.array([P]),G.dp),n,G.P_(Tg,G.dp),float(du),A.exp,G.P_(o,G.fp)); o=o/A.rn(du); ph=np.arange(n)*P/n; ph=np.minimum(ph,P-ph); m=ph>1.1*du+1.1*A.exp
    return (float(o[m].max()),float(-o[m].min()),int(((o[m]>0.6*o[0]).sum()))) if m.sum()>2 else (0.,0.,0)
def dewave(A,P,K=8):
    """fast rotators: take out a slowly evolving wave of period P (8 harmonics) that the detrending left behind"""
    g=A.den>0; t=A.t[g]; r=A.num[g]/A.den[g]; w=A.den[g].astype('f8'); x=2*(t-t[0])/max(t[-1]-t[0],1e-3)-1; K=int(min(K,max(1,np.floor(P/0.055)))); B=[]
    for k in range(1,K+1):
        c,s_=np.cos(2*np.pi*k*t/P),np.sin(2*np.pi*k*t/P); B+=[c,s_,c*x,s_*x,c*x*x,s_*x*x]
    B=np.array(B).T; m=np.ones(len(r),bool)
    for it in range(3):
        b=B[m]*w[m][:,None]; c=np.linalg.solve(b.T@B[m]+np.eye(B.shape[1])*1e-6*w.sum(),b.T@r[m]); d=r-B@c; z=d*np.sqrt(w); m=(z>-3.5)&(z<4)
    A.num[g]=(d*w).astype('f4')
def scramble(r,w,rng,L=4.0):
    n=len(r); b=int(round(L/G.DT)); k=int(np.ceil(n/b)); o=rng.permutation(k); idx=np.concatenate([np.arange(j*b,min((j+1)*b,n)) for j in o]); return r[idx],w[idx]
FAST=dict(ban=((0.4,2.0,10.),(2.0,8.0,19.6),(8.0,60.,29.42)),fd=(0.55,0.95))
def reach(A,rp=1.5,P=1.0):
    # expected S/N of an rp Earth-radius planet at period P, for this star and light curve
    d=0.75*float(G.T14(P,A.R1)); x=np.linspace(-0.1,0.1,401); from_=np.clip((0.5*(d+A.exp)-np.abs(x))/min(d,A.exp),0,1)*min(1.,d/A.exp); return float((rp*G.REARTH/A.R)**2*np.sqrt(A.den.sum()*np.trapezoid(from_**2,x)/P)/A.rn(d))
def star(st,e,cs,R,M,mode='real',rng=None,smin=5.5,npk=20,niter=7,pmin=0.4,pmax=42.,mintr=3):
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
    def other(x):
        if B is None: return
        o=(0,None)
        for d in np.arange(-1,1.01,0.5)*0.012:
            y=B.stats(x['P'],x['T0']-B.tref+d,x['dur'])
            if y and y['S']>o[0]: o=(y['S'],y)
        if o[1]: x.update(oS=o[1]['S'],odep=o[1]['depth'],ontr=o[1]['ntr'],onpos=o[1]['npos'],oS1=o[1]['S1'],ochi=o[1]['chi'])
        else: x.update(oS=0.,odep=0.,ontr=0)
    def keep(x,kind,it):
        u=uniq(A,x['P'],x['T0']-A.tref,x['dur']); x.update(it=it,kind=kind,epic=e,camps=info['camps'],src=prim,sig=sig,S3=u[0],Sup=u[1],nph=u[2]); other(x); res.append(x)
    it=0; junk=0; ntwo=0; nw=0
    while it<niter and junk<12:
        g=G.ffa(A,pmin=pmin,pmax=min(pmax,span/1.9 if len(P[prim])==1 else pmax),ngrp=2500,**FAST); info.setdefault('top',float(g[0].max())); C=[]
        for i in G.peaks(g[0],g[1],npk,smin=smin-0.9):
            b=A.refine(g[1][i],g[2][i],float(g[3][i])); x=A.stats(b[1],b[2],b[3])
            if x is None: continue
            x['sc']=score(x); x.update(P=b[1],T0=b[2]+A.tref,dur=b[3]); C.append(x)
        if not C: break
        x=max(C,key=lambda q:q['S']); good=[q for q in C if q['ntr']>=mintr]; best=max(good,key=lambda q:q['sc']) if good else None
        if best is not None and best['P']<3.2 and best['ntr']>=12 and best['sc']>=smin and nw<4:
            u=uniq(A,best['P'],best['T0']-A.tref,best['dur'])
            if u[0]>0.72*best['S'] or u[1]>0.8*best['S']: dewave(A,best['P']); nw+=1; info['rotP']=best['P']; info['nw']=nw; continue
        t2=[q for q in C if q['ntr']==2 and q['chf']<5 and q['S1']>4.0]; two=max(t2,key=lambda q:q['S']) if t2 else None; bs=best['sc'] if best is not None else 0.
        if two is not None and two['S']>=7.5 and two['S']>=0.6*x['S'] and two['S']>bs+1.0 and ntwo<4:
            keep(two,'two',it); ntwo+=1; A.mask(two['P'],two['T0']-A.tref,two['dur']); continue
        if x['S']>6.5 and (bs<smin or best['S']<0.6*x['S'] or best['chf']>6):   # the strongest peak is carried by odd dips: set the strongest one aside and look again
            c,N,D,k=A.events(x['P'],x['T0']-A.tref,x['dur']); rn=A.rn(x['dur']); es=-N/np.sqrt(D)/rn; j=int(np.argmax(es))
            if es[j]>4.5:
                t0=x['T0']-A.tref+c[j]*x['P']; junk+=1; m=np.abs(A.t-t0)<0.65*x['dur']+0.6*A.exp; rec=dict(epic=e,t=t0+A.tref,es=float(es[j]),dep=float(-N[j]/D[j]),dur=x['dur'],npt=int(m.sum()),bdep=np.nan,bes=np.nan)
                if B is not None:
                    q=np.abs(B.t+B.tref-t0-A.tref)<0.4*x['dur']+0.35*A.exp
                    if q.any(): rec['bdep']=float(-np.sum(B.num[q])/max(np.sum(B.den[q]),1e-30)); rec['bes']=float(-np.sum(B.num[q])/np.sqrt(max(np.sum(B.den[q]),1e-30)))
                info.setdefault('dips',[]).append(rec); A.num[m]=0; A.den[m]=0
                if (A.den>0).sum()<300: break
                continue
        if best is None or bs<smin: break
        keep(best,'multi',it); it+=1
        if bs<6.3: break
        A.mask(best['P'],best['T0']-A.tref,best['dur'])
        if (A.den>0).sum()<300: break
    info['junk']=junk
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
