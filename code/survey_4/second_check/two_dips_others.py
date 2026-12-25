"""do other stars of the campaign dim at the same moment?  K2SFF curves of random stars (data/cmp) + the other stars of the list; box of the listed length at the listed time; compared with the same average at all other times"""
from curves import *
import glob
def f0(x): return f'{x*1e6:.0f}'
mem={}
def stars(c):
    if c in mem: return mem[c]
    V=[]
    for fn in sorted(glob.glob(f'{B}data/cmp/*-c{c:02d}.txt')):
        try: a=np.genfromtxt(fn,delimiter=',',skip_header=1,usecols=(0,1))
        except Exception: continue
        k=np.isfinite(a).all(1); a=a[k]
        if len(a)>1500: V.append((int(os.path.basename(fn)[:9]),a[:,0],a[:,1]/np.median(a[:,1])-1))
    done={v[0] for v in V}
    for l in LINES:
        if c in l.camps and l.e not in done:
            d=fits.open(f'{B}data/sff/{l.e}-c{c:02d}.fits')[1].data; g=(d['MOVING']==0)&np.isfinite(d['FCOR'])&np.isfinite(d['T']); t=np.array(d['T'][g],float); y=np.array(d['FCOR'][g],float); V.append((l.e,t,y/np.median(y)-1)); done.add(l.e)
    mem[c]=V; return V
cache={}
def zmap(c,dur):
    k=(c,round(dur,4))
    if k in cache: return cache[k]
    V=stars(c); t0=min(v[1][0] for v in V); t1=max(v[1][-1] for v in V); tc=np.arange(t0,t1,0.02); Z=[];ids=[];sc=[]
    for e,t,y in V:
        A=spl(t,dtset(dur)[1]); pen=np.zeros(A.shape[1]); gd,sg,r=clip(y,A,pen,np.zeros(len(t),bool)); 
        if sg>6e-4: continue
        Q=bmat(A[gd],pen); r=y[gd]-Q@(Q.T@y[gd]); N,D=ses(t[gd],r,Q,dur,tc); ok=D>0.35*full(dur); z=np.where(ok,-N/np.sqrt(np.maximum(D,1e-9)),np.nan); v=z[np.isfinite(z)]
        for _ in range(6): s=np.std(v); v=v[np.abs(v-v.mean())<4*s]
        s=np.std(v); Z.append(z/s); ids.append(e); sc.append(s/np.sqrt(full(dur)))
    cache[k]=(tc,np.array(Z),ids,np.array(sc)); return cache[k]
if __name__=='__main__':
    want=[int(x) for x in sys.argv[1:]] or [l.id for l in LINES]; out={}
    for i in want:
        l=line(i); s=f'{i} {l.e} T{l.dur*24:.1f}h |'
        for x in l.tt:
            for c in l.camps:
                tc,Z,ids,sc=zmap(c,l.dur)
                if not tc[0]<x<tc[-1]: continue
                k=np.array([e!=l.e for e in ids]); Z1=Z[k]; j=int(round((x-tc[0])/0.02)); 
                with np.errstate(all='ignore'):
                    m=np.nanmean(np.clip(Z1,-6,6),0)*np.sqrt(np.isfinite(Z1).sum(0)); med=np.nanmedian(Z1,0)
                n=np.isfinite(Z1[:,j]).sum(); f3=int((Z1[:,j]>3).sum()); ok=np.isfinite(m)&(np.isfinite(Z1).sum(0)>0.5*len(Z1)); fr=(m[ok]>=m[j]).mean(); f3all=np.nanmean((Z1>3).sum(0)[ok])
                s+=f' C{c} {x:.2f}: {n} other stars, median noise {np.median(sc[k])*1e6:.0f} ppm, mean z x sqrt n = {m[j]:+.1f} (sd of this at all times {np.nanstd(m[ok]):.1f}; share of times with more {fr:.2f}), median z {med[j]:+.2f}, dips >3 sigma in {f3} (usual {f3all:.1f}) |'; out[(i,x)]=(c,int(n),float(m[j]),float(np.nanstd(m[ok])),float(fr),float(med[j]),f3,float(f3all))
        print(s,flush=True)
    pickle.dump(out,open(B+'out/others.pkl','wb'))
