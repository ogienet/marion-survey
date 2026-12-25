# stars that K2 watched in several campaigns: single dips of 2 to 13 hours, and pairs of like dips in two different campaigns
import os,sys,time,pickle,numpy as np,pandas as pd
B=os.path.abspath('.cache/marion/kep2')+os.sep; sys.path.insert(0,B); import k4_tools as T
DB='DATA_FOLDER/'; fold={'k2':os.path.abspath('.cache/marion/k2/data'),'k2b':DB+'k2b','k2c':DB+'k2c','k2d':DB+'k2d','k2e':DB+'k2e'}
DUR=(2.,3.,4.5,6.5,9.,13.)
def prep(p,sign=1.):
    out=[]
    for (a,dt,n,res,sig) in p:
        g=sig>0; w=np.where(g,1/np.maximum(sig,1e-9)**2,0.); out.append((a,dt,n,np.concatenate([[0],np.cumsum(w)]),np.concatenate([[0],np.cumsum(w*np.nan_to_num(res)*sign)]),np.concatenate([[0],np.cumsum(g)])))
    return out
def box(q,h):
    a,dt,n,cw,cf,cn=q; k=max(1,int(round(h/2/24/dt-.5))); i=np.arange(n); lo=np.maximum(i-k,0); hi=np.minimum(i+k+1,n); W=cw[hi]-cw[lo]; N=cn[hi]-cn[lo]; ok=(W>0)&(N>=.55*(2*k+1)); F=-(cf[hi]-cf[lo]); return np.where(ok,F/np.sqrt(np.maximum(W,1e-30)),np.nan),np.where(ok,F/np.maximum(W,1e-30),np.nan),a+i*dt
def events(p,sign=1.,thr=5.):
    """all single dips above thr sigma: time, sigma (after the star's own red noise), length, depth"""
    Q=prep(p,sign)
    if not Q: return [],{}
    be={}; Z=[]
    for h in DUR:
        R=[box(q,h) for q in Q]; z=np.concatenate([r[0] for r in R]); f=np.isfinite(z)
        if f.sum()<200: continue
        b=max(1.,1.4826*np.median(np.abs(z[f]-np.median(z[f])))); be[h]=b; Z.append((h,z/b,np.concatenate([r[1] for r in R]),np.concatenate([r[2] for r in R])))
    if not Z: return [],be
    A=np.stack([z[1] for z in Z]); A0=np.where(np.isfinite(A),A,-9.); t=Z[0][3]; ev=[]; best=A0.max(0)
    while True:
        j=int(np.argmax(best))
        if best[j]<thr or len(ev)>=40: break
        m=int(np.argmax(A0[:,j])); h=Z[m][0]; ev.append((float(t[j]),float(best[j]),h,float(Z[m][2][j]))); best[np.abs(t-t[j])<max(h,6.)*.9/24+.1]=-9.
    return ev,be
def at(p,t0,h,be,sign=1.):
    """the same box in the other version of the light"""
    b=(-9.,np.nan)
    for q in prep(p,sign):
        if q[0]-1<t0<q[0]+q[1]*q[2]+1:
            z,d,t=box(q,h); k=np.abs(t-t0)<.12
            if k.any() and np.isfinite(z[k]).any(): j=np.nanargmax(np.where(k,z,np.nan)); b=max(b,(float(z[j]/be.get(h,1.)),float(d[j])))
    return b
def go(sign=1.,out='duo.pkl'):
    KD={k:T.K2D(f) for k,f in fold.items()}; R=[]; t0=time.time(); n=0
    for k,d in KD.items():
        for e in T.multi(d):
            if e not in d.st.index: continue
            n+=1; p=T.kdp(d,e,'E'); ev,be=events(p,sign)
            if len(ev)<2: continue
            ps=T.kdp(d,e,'S'); evs,bs=events(ps,sign) if ps else ([],{}); W=[(c,float(z['tref'].min()),float(z['tref'].max())) for c,j,i in d.at[e] for z in [d.f[j]]]; L=[]
            for (t,s,h,dep) in ev:
                c=next((c for c,a,b in W if a-1<t<b+1),0); s2,d2=at(ps,t,h,bs,sign) if ps else (-9.,np.nan); L.append((c,t,s,h,dep,s2,d2))
            R.append((k,int(e),L,W,len(ev),len(evs)))
            if n%2000==0: print(n,round(time.time()-t0),'s',flush=True)
    pickle.dump(R,open(B+'out'+os.sep+out,'wb')); print('done',n,'stars',len(R),'with two or more dips',round(time.time()-t0),'s',flush=True)
if __name__=='__main__': go(); go(-1.,'duo_inv.pkl')
