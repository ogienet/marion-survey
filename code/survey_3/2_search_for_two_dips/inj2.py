# fake planets with long years, put into the cleaned K2 light: how many come back from the two-dip search?
# usage: inj2.py <group> <number> <out.parquet> <seed>
import sys,os,glob,time,numpy as np,pandas as pd,batman; sys.path.insert(0,'/home/claude/marion/two'); import two
H='/home/claude/marion/'; grp,N,out,seed=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]); rng=np.random.default_rng(seed)
W=H+grp+'/data/'; s=pd.read_parquet(W+'sample_k2.parquet').drop_duplicates('epic').set_index('epic'); L=[]
for d in sorted(glob.glob(W+'cl/c*')):
    c=int(os.path.basename(d)[1:4])
    if os.path.exists(d+'/done') and c not in (0,111,112) and not d.endswith('p'): ep=np.load(d+'/epic.npy'); L+=[(d,c,a,int(e)) for a,e in enumerate(ep) if int(e) in s.index]
pick=[L[i] for i in rng.permutation(len(L))[:N]]; pick.sort(); C={}; R=[]; t0=time.time()
def model(t,P,T0,rp,a,b,u=(.45,.2)):
    p=batman.TransitParams(); p.t0=T0; p.per=P; p.rp=rp; p.a=a; p.inc=np.degrees(np.arccos(min(1,b/a))); p.ecc=0; p.w=90; p.u=list(u); p.limb_dark='quadratic'; return batman.TransitModel(p,t,supersample_factor=5,exp_time=two.DT).light_curve(p)
for d,c,a,e in pick:
    if d not in C: C.clear(); C[d]={k:np.load(d+f'/{k}.npy',mmap_mode='r') for k in ('T','rE','wE','rS','wS')}
    A=C[d]; q=s.loc[e]; Rs,Ms=float(q.R),float(q.M); t=np.array(A['T'][a]); x=[np.array(A[k][a]) for k in ('rE','wE','rS','wS')]
    if not(Rs>0 and Ms>0) or (x[1]>0).sum()<800: continue
    P=float(np.exp(rng.uniform(np.log(18),np.log(75)))); Rp=float(np.exp(rng.uniform(np.log(1.),np.log(4.)))); b=float(rng.uniform(0,.95)); g=np.isfinite(t); lo,hi=t[g].min(),t[g].max(); T0=float(rng.uniform(lo,lo+P)); aR=4.2083*Ms**(1/3.)*P**(2/3.)/Rs; k=Rp*.0091577/Rs; m=np.ones(len(t)); m[g]=model(t[g].astype('f8'),P,T0,k,aR,b)
    x[0]=x[0]+(m-1).astype('f4'); x[2]=x[2]+(m-1).astype('f4'); D,zp=two.star(*x,Rs,Ms,1.); ev=T0+np.arange(0,6)*P; ev=ev[(ev<=hi)]
    hit=[]
    for tt in ev:
        z=[(y[2],y[3],y[4]) for y in D if np.isfinite(t[y[0]]) and abs(t[y[0]]-tt)<.09]
        hit.append(max(z) if z else (0,0,0))
    ok=[h for h in hit if h[0]>=5.2 and h[1]>=3.2]; R.append(dict(grp=grp,epic=e,camp=c,Kp=float(q.Kp),R=Rs,M=Ms,Teff=float(q.Teff) if q.Teff==q.Teff else np.nan,P=P,Rp=Rp,b=b,T0=T0,n_dips=len(ev),n_found=len(ok),z=[round(float(h[0]),1) for h in hit],zpos=float(zp),found=len(ok)>=2 and (zp<4.6 or zp<.9*min(h[0] for h in ok))))
pd.DataFrame(R).to_parquet(out); print(grp,len(R),'fake planets',round(time.time()-t0),'s; found',int(sum(r['found'] for r in R)),'INJ2DONE',flush=True)
