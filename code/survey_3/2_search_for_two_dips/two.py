# two-dip search of the cleaned K2 light: planets with a year of 12 to 80 days that cross their star only twice while K2 watched
# usage: two.py <group> <out.pkl> [down]     group = k2 k2b k2c k2d k2e;  down = search the light upside down (every find is noise)
import sys,os,glob,time,numpy as np,pandas as pd,numba as nb
DT=0.0204335981; H='/home/claude/marion/'
@nb.njit(cache=True)
def slide(r,w,h):
    """for every cadence: sum of r*w and of w, and number of good cadences, in the window of h cadences to each side"""
    n=len(r); N=np.zeros(n); D=np.zeros(n); K=np.zeros(n,np.int32); a=0.;b=0.;k=0
    for i in range(min(h+1,n)):
        a+=r[i]*w[i]; b+=w[i]; k+=w[i]>0
    for i in range(n):
        N[i]=a;D[i]=b;K[i]=k
        j=i+h+1
        if j<n: a+=r[j]*w[j]; b+=w[j]; k+=w[j]>0
        j=i-h
        if j>=0: a-=r[j]*w[j]; b-=w[j]; k-=w[j]>0
    return N,D,K
def mad(x): x=x[np.isfinite(x)]; return 1.4826*np.median(np.abs(x-np.median(x))) if len(x)>50 else np.nan
def zser(r,w,h,sg=1.):
    """strength of a dip of 2h+1 cadences centred on every cadence, in units of the noise that this star shows at that length; depth and error"""
    N,D,K=slide(r.astype('f8')*sg,w.astype('f8'),h); g=(K>=.6*(2*h+1))&(D>0); s=np.full(len(r),np.nan); s[g]=-N[g]/np.sqrt(D[g]); m=mad(s)
    d=np.full(len(r),np.nan); e=d.copy(); d[g]=-N[g]/D[g]; e[g]=m/np.sqrt(D[g]); return s/m if np.isfinite(m) and m>0 else s*np.nan,d,e,m
def T14(P,R,M): R1=R*1.06/(4.2083*M**(1/3.)); return P/np.pi*np.arcsin(min(1,R1*P**(-2/3.)))
def star(rE,wE,rS,wS,R,M,sg,nmax=8,z0=4.5):
    """single dips that both versions of the light show: list of (cadence, half length, zE, zS, depth, err)"""
    n=len(rE); L=sorted({max(2,int(round(T14(40.,R,M)*f/2/DT-.5))) for f in (.5,.75,1.,1.3)}); C=[]; zp=0.
    for h in L:
        z,d,e,m=zser(rE,wE,h,sg)
        if not np.isfinite(z).any(): continue
        y,dS,eS,mS=zser(rS,wS,h,sg); zp=max(zp,np.nanmax(-z)); f=np.where(np.isfinite(z),z,-9)
        # local maxima above z0 with light on both sides
        k=np.where(f>z0)[0]
        for i in k:
            a,b=max(0,i-2),min(n,i+3)
            if f[i]<f[a:b].max(): continue
            q=2*h+1; l0,l1=max(0,i-h-1-q),max(0,i-h-1); r0,r1=min(n,i+h+2),min(n,i+h+2+q);
            if (wE[l0:l1]>0).sum()<.6*q or (wE[r0:r1]>0).sum()<.6*q: continue
            yy=np.nanmax(y[a:b]) if np.isfinite(y[a:b]).any() else np.nan; C.append((i,h,f[i],yy,d[i],e[i],dS[i]))
    C.sort(key=lambda c:-c[2]); out=[]
    for c in C:
        if all(abs(c[0]-o[0])>c[1]+o[1]+2 for o in out): out.append(c)
        if len(out)>=nmax: break
    return out,zp
def run(grp,sg=1.):
    W=H+grp+'/data/'; s=pd.read_parquet(W+'sample_k2.parquet').drop_duplicates('epic').set_index('epic'); rows=[]; ncov={}
    for d in sorted(glob.glob(W+'cl/c*')):
        nm=os.path.basename(d); c=int(nm[1:4])
        if not os.path.exists(d+'/done'): continue
        t0=time.time(); ep=np.load(d+'/epic.npy'); A={k:np.load(d+f'/{k}.npy',mmap_mode='r') for k in ('T','rE','wE','rS','wS')}; m=A['T'].shape[1]; ev=[]; hot=np.zeros(m); ns=0
        for a,e in enumerate(ep):
            e=int(e)
            if e not in s.index: continue
            q=s.loc[e]; R,M=float(q.R),float(q.M)
            if not (R>0 and M>0): continue
            x=[np.array(A[k][a]) for k in ('rE','wE','rS','wS')]
            if (x[1]>0).sum()<800: continue
            ns+=1; D,zp=star(*x,R,M,sg); t=np.array(A['T'][a])
            for i,h,z,y,dd,ee,ds in D: ev.append((e,c,nm,a,i,float(t[i]) if np.isfinite(t[i]) else np.nan,h,z,y,dd,ee,ds,zp)); hot[max(0,i-h):i+h+1]+=1
        v=pd.DataFrame(ev,columns=['epic','camp','dir','row','i','t','h','zE','zS','depth','err','depthS','zpos']); v['crowd']=[hot[max(0,i-1):i+2].max() for i in v.i]; v['ns']=ns; v['hotmed']=np.median(hot[hot>0]) if (hot>0).any() else 0; rows.append(v); print(grp,nm,ns,'stars',len(v),'single dips',f'{time.time()-t0:.0f} s',flush=True)
    return pd.concat(rows,ignore_index=True)
if __name__=='__main__':
    v=run(sys.argv[1],-1. if 'down' in sys.argv[3:] else 1.); v['grp']=sys.argv[1]; v.to_pickle(sys.argv[2]); print('TWODONE',sys.argv[1],len(v),flush=True)
