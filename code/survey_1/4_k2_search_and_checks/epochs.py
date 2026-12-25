# for every single dip of the K2 finds with few dips: how many other red dwarfs of the same campaign also dim at that moment by more than 3 sigma?
import sys,os,numpy as np,pandas as pd; B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path[:0]=[B+'code',B+'pkg']; import top,run_k2 as R; from tpfvet import tmpl; D=top.data()
A=pd.concat([pd.read_csv('/home/claude/marion/final/marion_all.csv'),pd.read_csv('/home/claude/marion/final/marion_g_all.csv')]); A=A[(A.tel=='K2')&(A.dips<=13)]; have={int(e) for d in D.f for e in d['epic']}; A=A[A.id.isin(have)]
def single(t,r,w,T0,du): k=np.where(np.abs(t-T0)<1.5*du,tmpl(t-T0,du),0.); g=(k>0)&(w>0); d=(k[g]**2*w[g]).sum(); return -(k[g]*r[g]*w[g]).sum()/np.sqrt(d) if d>0 and g.sum()>=2 else np.nan
C={}
for d in D.f:
    c=int(d['camp']); m=len(d['tref']); x=2*np.arange(m)/(m-1.)-1
    for i,e in enumerate(d['epic']):
        q=d['tc'][i]; t=d['tref']+q[0]+q[1]*x+q[2]*x*x+q[3]*x**3; r,w=R.Data.dec(d['fS'][i],d['sS'][i],d['cS'][i],d['bS'][i])
        if (w>0).sum()<300: r,w=R.Data.dec(d['fE'][i],d['sE'][i],d['cE'][i],d['bE'][i])
        C.setdefault(c,[]).append((int(e),t,np.clip(r,-1e9,4/np.sqrt(np.maximum(w,1e-12))),w))
for a in A.itertuples():
    out=[]
    for c,L in C.items():
        me=[z for z in L if z[0]==int(a.id)]
        if not me: continue
        t=me[0][1]; g=np.isfinite(t); T0=getattr(a,'T0')-2454833; n0,n1=np.ceil((t[g].min()-T0)/a.P),np.floor((t[g].max()-T0)/a.P); oth=[z for z in L if z[0]!=int(a.id)]
        for n in np.arange(n0,n1+1):
            Tm=T0+n*a.P; s0=single(*me[0][1:],Tm,a.dur/24)
            if not np.isfinite(s0): continue
            s=np.array([single(z[1],z[2],z[3],Tm,a.dur/24) for z in oth[::max(1,len(oth)//400)]]); s=s[np.isfinite(s)]; out.append((c,round(Tm,2),round(s0,1),round(100*np.mean(s>3),1)))
    bad=[o for o in out if o[3]>=5]; print(a.name if isinstance(a.name,str) else a.star,a.star,f'P {a.P:.3f}',len(out),'dips; share of other stars dimming at each (%):',[o[3] for o in out],'| own sigma',[o[2] for o in out],'BAD' if bad else '',flush=True)
