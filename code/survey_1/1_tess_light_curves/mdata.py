# Marion Survey on a PC: detector tables, star positions and light curves straight from the raw TESS image cubes
# usage: python mdata.py tables
#        python mdata.py run <plan.parquet> <stars.parquet> <out folder> <threads>     (start several; each takes the next free sector)
import os, sys, io, time, threading, ctypes, numpy as np, pandas as pd, requests, warnings
import concurrent.futures as cf
warnings.filterwarnings('ignore')
D=os.path.dirname(os.path.abspath(__file__))+os.sep; TB=D+'tab'+os.sep; os.makedirs(TB,exist_ok=True)
L=ctypes.CDLL(D+('mlib.dll' if os.name=='nt' else 'mlib.so')); fp=ctypes.POINTER(ctypes.c_float); up=ctypes.POINTER(ctypes.c_ubyte)
L.clean.argtypes=[ctypes.c_int,fp,up,ctypes.c_float,ctypes.c_float,ctypes.c_float,fp,fp,fp]
DT=600.0/86400.0; BAD=1|2|4|8|16|32|128|512|1024|2048|16384
B='https://stpubdata.s3.amazonaws.com/tess/public/mast/'; loc=threading.local()
def S():
    if not hasattr(loc,'s'):
        loc.s=requests.Session(); loc.s.mount('https://',requests.adapters.HTTPAdapter(pool_connections=2,pool_maxsize=2,max_retries=2))
    return loc.s
class Gate:
    """keeps the download speed under the number of megabytes a second written in rate.txt (0 = no limit), shared by all workers"""
    def __init__(s,share=1): s.lk=threading.Lock(); s.t=time.time(); s.share=share; s.r=0; s.last=0; s.n=0
    def take(s,n):
        with s.lk:
            now=time.time()
            if now-s.last>5:
                s.last=now
                try: s.r=float(open(D+'rate.txt').read())*1e6/s.share
                except Exception: s.r=0
            s.n+=n
            if s.r<=0: return
            s.t=max(s.t,now-1.5)+n/s.r; w=s.t-now
        if w>0: time.sleep(w)
gate=Gate(int(os.environ.get('SHARE','1')))
def rng(u,a,b,n=6):
    for k in range(n):
        try:
            gate.take(b-a); r=S().get(u,headers={'Range':f'bytes={a}-{b-1}'},timeout=60)
            if r.status_code==206 and len(r.content)==b-a: return r.content
            if r.status_code in (403,404,416): return None
        except Exception: pass
        time.sleep(.5+1.5*k)
    return None
K=['RADESYS','EQUINOX','WCSAXES','CTYPE1','CTYPE2','CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2','A_ORDER','B_ORDER']+[f'{x}_{i}_{j}' for x in 'AB' for i in range(5) for j in range(5) if 2<=i+j<=4]
def table(s,cam,ccd):
    """times, quality, sky map and byte layout of one detector in one sector"""
    f=f'{TB}{s:04d}_{cam}_{ccd}.npz'
    if os.path.exists(f):
        try:
            z=np.load(f); return dict(u=str(z['u']),off=int(z['off']),nt=int(z['nt']),nc=int(z['nc']),nr=int(z['nr']),t=z['t'],q=z['q'],h=str(z['h']),bc=z['bc'])
        except Exception: pass
    from astropy.io import fits
    u=f'{B}tess-s{s:04d}-{cam}-{ccd}-cube.fits'; b=rng(u,0,2880*6)
    if b is None: return None
    p=2880
    while b[p:p+8]!=b'XTENSION': p+=2880
    e=p
    while b'END     ' not in [b[e+i:e+i+8] for i in range(0,2880,80)]: e+=2880
    H=fits.Header.fromstring(b[p:e+2880].decode('ascii','replace')); nt,nc,nr=H['NAXIS2'],H['NAXIS3'],H['NAXIS4']; off=e+2880; end=off+((nt*nc*nr*8+2879)//2880)*2880
    size=int(S().head(u,timeout=60).headers['Content-Length']); tb=rng(u,end,size); T=fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode().ljust(2880)+tb))[1]; d=T.data; t=0.5*(np.array(d['TSTART'],'f8')+np.array(d['TSTOP'],'f8')); q=np.array(d['DQUALITY'],'i4'); bc=np.array(d['BARYCORR'],'f8')
    good=np.where((q==0)&np.isfinite(t)&(t>0))[0]; m=good[len(good)//2]; h=fits.Header(); h['NAXIS']=2; h['NAXIS1']=nc; h['NAXIS2']=nr
    for k in K:
        if k in T.columns.names:
            v=d[k][m]
            if isinstance(v,(str,np.str_)): h[k]=str(v).strip()
            elif np.isfinite(v): h[k]=int(v) if k in('WCSAXES','A_ORDER','B_ORDER') else float(v)
    hs=h.tostring(); tmp=f'{TB}x{s:04d}_{cam}_{ccd}_{threading.get_ident()}.npz'; np.savez_compressed(tmp,u=u,off=off,nt=nt,nc=nc,nr=nr,t=t,q=q,h=hs,bc=bc); os.replace(tmp,f); return dict(u=u,off=off,nt=nt,nc=nc,nr=nr,t=t,q=q,h=hs,bc=bc)
def wcs(T):
    from astropy.io import fits; from astropy.wcs import WCS
    return WCS(fits.Header.fromstring(T['h']))
def yr(s): return 2018.6+(s-1)*27.4/365.25
def pm(ra,dec,pmra,pmdec,dy): return ra+np.nan_to_num(pmra)*dy/3.6e6/np.cos(np.radians(dec)), dec+np.nan_to_num(pmdec)*dy/3.6e6
def alltables(secs=range(1,112),nthr=24):
    J=[(s,c,k) for s in secs for c in (1,2,3,4) for k in (1,2,3,4)]; t0=time.time()
    def one(j):
        for _ in range(3):
            try: return table(*j)
            except Exception as e: time.sleep(1)
        return None
    with cf.ThreadPoolExecutor(nthr) as ex: T=list(ex.map(one,J))
    print('detector tables',sum(t is not None for t in T),'of',len(J),round(time.time()-t0),'s',flush=True); return dict(zip(J,T))
def _where(a):
    (s,c,k),T,ra0,de0,pr,pd_,tid=a
    if T is None: return None
    w=wcs(T); a0,d0=w.all_pix2world([[1068,1024]],0)[0]; ra,de=pm(ra0,de0,pr,pd_,yr(s)-2000.)
    cs=np.sin(np.radians(de))*np.sin(np.radians(d0))+np.cos(np.radians(de))*np.cos(np.radians(d0))*np.cos(np.radians(ra-a0)); m=np.where(cs>np.cos(np.radians(9.6)))[0]
    if not len(m): return None
    try: xy=w.all_world2pix(np.stack([ra[m],de[m]],1),0,quiet=True)
    except Exception: xy=w.wcs_world2pix(np.stack([ra[m],de[m]],1),0)
    ok=(xy[:,0]>47)&(xy[:,0]<2088)&(xy[:,1]>3)&(xy[:,1]<2044)
    return pd.DataFrame(dict(tid=tid[m][ok].astype('int64'),s=np.int16(s),cam=np.int8(c),ccd=np.int8(k),x=xy[ok,0].astype('f4'),y=xy[ok,1].astype('f4')))
def plan(g,secs,T,nthr=16):
    a=(g.ra.values,g.dec.values,g.pmra.values,g.pmdec.values,g.tid.values); J=[((s,c,k),T.get((s,c,k)),*a) for s in secs for c in (1,2,3,4) for k in (1,2,3,4)]
    with cf.ThreadPoolExecutor(nthr) as ex: o=[x for x in ex.map(_where,J) if x is not None]
    return pd.concat(o,ignore_index=True).drop_duplicates(['tid','s'])
def prf(ny,nx,x,y,s=0.80,w=0.12,s2=1.7):
    from scipy.special import erf
    yy,xx=np.mgrid[:ny,:nx].astype(float)
    def g(sg):
        a=0.5*(erf((xx+.5-x)/sg/2**.5)-erf((xx-.5-x)/sg/2**.5)); b=0.5*(erf((yy+.5-y)/sg/2**.5)-erf((yy-.5-y)/sg/2**.5)); return a*b
    return (1-w)*g(s)+w*g(s2)
def clean(y,ok,dt,kmin,edge=0.09):
    n=len(y); y=np.ascontiguousarray(y,'f4'); o=np.ascontiguousarray(ok,'u1'); res=np.zeros(n,'f4'); w=np.zeros(n,'f4'); info=np.zeros(6,'f4')
    rc=L.clean(n,y.ctypes.data_as(fp),o.ctypes.data_as(up),dt,kmin,edge,res.ctypes.data_as(fp),w.ctypes.data_as(fp),info.ctypes.data_as(fp)); return rc,res,w,info
def smooth_bg(bg,ok):
    """sky level averaged over about an hour where it is calm, raw where it moves"""
    n=len(bg); z=np.where(ok,bg,np.nan); k=3; P=np.full((2*k+1,n),np.nan)
    for i in range(-k,k+1):
        if i<0: P[i+k,:i]=z[-i:]
        elif i>0: P[i+k,i:]=z[:-i]
        else: P[k]=z
    m=np.nanmean(P,0); d=z-m; s=1.4826*np.nanmedian(np.abs(d-np.nanmedian(d))); lo=np.sqrt(np.nanmean((P-m)**2,0)); return np.where(lo>2.2*s,z,m)
def pixrows(T,x,y,hw=5,hh=2):
    c=int(np.clip(round(x),hw+44,T['nc']-45-hw)); r=int(np.clip(round(y),hh,T['nr']-31-hh)); nt=T['nt']; n=2*hw+1; out=np.empty(((2*hh+1)*n,nt),'f4')
    for j,rr in enumerate(range(r-hh,r+hh+1)):
        a=T['off']+((rr*T['nc']+c-hw)*nt)*8; b=rng(T['u'],a,a+n*nt*8)
        if b is None: return None
        out[j*n:(j+1)*n]=np.frombuffer(b,'>f4')[::2].astype('f4').reshape(n,nt)
    return out,(x-(c-hw),y-(r-hh)),(2*hh+1,n)
def one(a):
    tid,T,x,y,km,tm,hw=a
    try:
        p=pixrows(T,x,y,hw,2)
        if p is None: return tid,None
        f,(cx,cy),(ny,nx)=p; t=T['t']; q=T['q']; good=np.isfinite(t)&((q&BAD)==0)&(t>0)
        if good.sum()<200: return tid,None
        cad=np.median(np.diff(t[good][:400])); dt=1800/86400. if cad>0.015 else DT; tt=t[good]; i=np.rint((tt-tt[0])/dt).astype(int); n=i[-1]+1; st=np.r_[0,np.flatnonzero(np.diff(i))+1]; ii=i[st]
        k=np.zeros(n,int); k[ii]=np.diff(np.r_[st,len(i)]); H=np.add.reduceat(f[:,good],st,axis=1)/k[ii]; G=np.zeros((n,f.shape[0]),'f4'); G[ii]=H.T; ok=k>=(2 if cad<0.005 else 1); fin=np.isfinite(G).all(1); ok&=fin; G[~fin]=0; yy,xx=np.mgrid[:ny,:nx]; r=np.hypot(xx-cx,yy-cy).ravel(); med=np.median(G[ok],0)
        F0=10**(-0.4*(tm-20.44)); pr=prf(ny,nx,cx,cy).ravel(); ring=np.where(r>3.0)[0]; lo=ring[np.argsort(med[ring])[:max(9,int(.6*len(ring)))]]; bg=np.median(G[:,lo],1); bg=smooth_bg(bg,ok); best=None
        for rad in (1.1,1.6,2.2):
            ap=r<=rad
            if ap.sum()<3: ap=r<=1.6
            y_=G[:,ap].sum(1)-bg*ap.sum(); m=np.median(y_[ok])
            if not m>0: continue
            y_=np.where(ok,y_/m-1,0); g2=ok&np.isfinite(y_); rc,res,w,info=clean(np.where(g2,y_,0).astype('f4'),g2,dt,km)
            if rc: continue
            # light in the aperture compared with what this star alone should give: corrects for neighbours and picks the aperture that is best for THIS star
            dil=float(np.clip(m/max(F0*pr[ap].sum(),1e-9),0.8,200.)); q_=float(info[0])*dil
            if best is None or q_<best[0]: best=(q_,rad,res,w,info,m,dil)
        if best is None: return tid,None
        nz,rad,res,w,info,m,dil=best; return tid,(tt[0],dt,n,res*dil,np.where(w>0,dil/np.sqrt(np.maximum(w,1e-12)),0).astype('f4'),np.array([info[0]*dil,info[1],info[2],info[3],info[4],info[5],rad,m,dil],'f4'))
    except Exception as e: return tid,repr(e)[:120]
def common(R,C):
    """steps where a whole detector is noisier than usual count for less"""
    T0=np.array([r[1] for r in R]); dt=np.array([r[2] for r in R]); n=np.array([r[3] for r in R]); sig=[r[5] for r in R]; res=[r[4] for r in R]; nd=0
    for c in np.unique(C):
        k=np.where(C==c)[0]
        if len(k)<14: continue
        if len(k)>400: k0=k[np.linspace(0,len(k)-1,400).astype(int)]
        else: k0=k
        d=dt[k[0]]; tr=T0[k].min(); of=np.rint((T0-tr)/d).astype(int); N=(of[k]+n[k]).max(); Z=np.full((len(k0),N),np.nan,'f4')
        for a,i in enumerate(k0):
            b=sig[i]>0; z=np.full(n[i],np.nan,'f4'); z[b]=res[i][b]/sig[i][b]; Z[a,of[i]:of[i]+n[i]]=z
        cnt=np.isfinite(Z).sum(0); sd=1.4826*np.nanmedian(np.abs(Z),0); M=np.nanmedian(Z,0); sd=np.where(cnt>=12,sd,1.); M=np.where(cnt>=12,M,0.); sd[~np.isfinite(sd)]=1; M[~np.isfinite(M)]=0; e=1.25/np.sqrt(np.maximum(cnt,1)); sd=np.where(sd>1+2.2*e,sd,1); m2=np.where(np.abs(M)>3*e,(M/.45)**2,0); fac=np.sqrt(sd**2*(1+m2)); fac=np.where((sd>2.5)|(np.abs(M)>1.2),0,fac); nd+=int((fac!=1).sum())
        for i in k: sig[i]=sig[i]*fac[of[i]:of[i]+n[i]].astype('f4')
    return sig,nd
def save(f,s,R,C,tm):
    sig,nd=common(R,C); n=np.array([r[3] for r in R]); off=np.concatenate([[0],np.cumsum(n)]).astype('i8'); v=np.concatenate(sig); r=np.concatenate([x[4] for x in R]); med=np.array([np.median(g[g>0]) if (g>0).any() else 1. for g in sig]); step=np.maximum(2e-5,med/12).astype('f4')
    q=np.clip(np.rint(r/np.repeat(step,n)),-32767,32767).astype('i2'); q[v<=0]=0; code=np.where(v>0,np.clip(1+np.rint(40*np.log10(np.maximum(v,1e-9)/5e-5)),1,255),0).astype('u1')
    t=f+'.tmp.npz'; np.savez(t,q=q,code=code,tid=np.array([x[0] for x in R]),t0=np.array([x[1] for x in R]),dt=np.array([x[2] for x in R]),n=n,off=off,cc=C,crowd=np.array([1/x[6][8] for x in R],'f4'),tmag=tm.astype('f4'),step=step,info=np.array([x[6] for x in R],'f4')); os.replace(t,f); return nd
def run(planf,starf,out,nthr):
    P=pd.read_parquet(planf); g=pd.read_parquet(starf,columns=['tid','T','kmin']).set_index('tid'); os.makedirs(out,exist_ok=True); size=P.groupby('s').size(); weight={s:v*(1 if s<27 else 3 if s<56 else 9) for s,v in size.items()}
    for s in sorted(weight,key=lambda s:-weight[s]):
        f=f'{out}{os.sep}s{s:03d}.npz'
        if os.path.exists(f): continue
        try: os.close(os.open(f+'.lock',os.O_CREAT|os.O_EXCL))
        except FileExistsError: continue
        q=P[P.s==s].sort_values(['cam','ccd','y','x']); t0=time.time(); b0=gate.n; TT={(c,k):table(s,c,k) for c,k in set(zip(q.cam,q.ccd))}; q=q[[TT[(c,k)] is not None for c,k in zip(q.cam,q.ccd)]]; km=g.kmin.reindex(q.tid).values; tm=g['T'].reindex(q.tid).values
        J=[(int(a),TT[(b,c)],float(x),float(y),float(u),float(v),5) for a,b,c,x,y,u,v in zip(q.tid,q.cam,q.ccd,q.x,q.y,km,tm)]
        with cf.ThreadPoolExecutor(nthr) as ex: X=list(ex.map(one,J,chunksize=1))
        err=[x[1] for x in X if isinstance(x[1],str)]; m=np.array([isinstance(x[1],tuple) for x in X]); R=[(x[0],)+x[1] for x in X if isinstance(x[1],tuple)]
        if R: C=(q.cam.values.astype(int)*10+q.ccd.values)[m]; nd=save(f,s,R,C,tm[m])
        else: nd=0
        os.remove(f+'.lock'); dt=time.time()-t0; print(f'sector {s}: {len(R)}/{len(J)} stars, {dt:.0f} s, {(gate.n-b0)/1e9:.1f} GB, {(gate.n-b0)/1e6/dt:.0f} MB/s, median noise {np.median([x[6][0] for x in R])*1e6 if R else 0:.0f} ppm, down-weighted {nd}, errors {len(err)} {err[:1]}',flush=True)
    print('no sector left',flush=True)
if __name__=='__main__':
    if sys.argv[1]=='tables': alltables()
    else: run(sys.argv[2],sys.argv[3],sys.argv[4],int(sys.argv[5]))
