# Marion Survey: the coherent multi-year box search on a graphics card
import os, sys, glob, math, numpy as np
from numba import njit
if os.name=='nt':
    for _sp in sys.path:
        if _sp.endswith('site-packages'):
            for _p in glob.glob(os.path.join(_sp,'nvidia','*','bin')): os.add_dll_directory(_p); os.environ['PATH']=_p+os.pathsep+os.environ['PATH']
import cupy as cp
DT=0.0204335981/3; WD=(2,3,4,5,6,8,10,12,14,16,20,24); PSPLIT=38.0
SRC=r'''
typedef long long i64; typedef unsigned long long u64;
struct CH { i64 x; int cnt; int off; int len; int pad; };
static __device__ __forceinline__ i64 cdiv(i64 a,i64 b){ i64 q=a/b; return (a%b!=0 && a>0) ? q+1 : q; }   // ceiling, b>0
__constant__ int W[12]={2,3,4,5,6,8,10,12,14,16,20,24};
extern "C" __global__ void fold(const float2* __restrict__ dat,const int* __restrict__ off,const int* __restrict__ len,const i64* __restrict__ A,const int nch,
  const i64* __restrict__ PP,const int* __restrict__ NB,const int* __restrict__ WM,const int i0,const float dmin1,u64* __restrict__ OUT)
{
  extern __shared__ char sh[];
  const int i=i0+blockIdx.x, BS=blockDim.x, t=threadIdx.x, nb=NB[i], wm=WM[i]; const i64 pp=PP[i];
  CH* ch=(CH*)sh; float2* E=(float2*)(ch+nch); float2* S=E+BS;
  for(int c=t;c<nch;c+=BS){ i64 a=A[c]; i64 m0=cdiv(((i64)(1-nb)<<32)-a,pp); i64 x=a+m0*pp; i64 lim=(i64)len[c]<<32; ch[c].x=x; ch[c].cnt=x<lim?(int)((lim-1-x)/pp)+1:0; ch[c].off=off[c]; ch[c].len=len[c]; }
  __syncthreads();
  for(int j=t;j<nb;j+=BS){ float sn=0,sd=0;
    for(int c=0;c<nch;c++){ i64 x=ch[c].x+((i64)j<<32); const unsigned n=ch[c].len; const float2* d=dat+ch[c].off;
      for(int m=ch[c].cnt;m>0;m--){ unsigned s=(unsigned)(int)(x>>32); if(s<n){ float2 v=d[s]; sn+=v.x; sd+=v.y; } x+=pp; } }
    S[j+1]=make_float2(sn,sd); }
  __syncthreads();
  for(int k=t;k<24;k+=BS) S[nb+1+k]=S[1+k%nb];
  if(t==0) S[0]=make_float2(0,0);
  __syncthreads();
  const int M=nb+24, L=(M+BS-1)/BS; int a=t*L+1, b=(t+1)*L; if(b>M)b=M;
  float2 acc=make_float2(0,0); for(int k=a;k<=b;k++){ acc.x+=S[k].x; acc.y+=S[k].y; S[k]=acc; }
  E[t]=acc; __syncthreads();
  if(t==0){ float2 q=make_float2(0,0); for(int k=0;k<BS;k++){ float2 v=E[k]; E[k]=q; q.x+=v.x; q.y+=v.y; } }
  __syncthreads();
  acc=E[t]; for(int k=a;k<=b;k++){ S[k].x+=acc.x; S[k].y+=acc.y; }
  __syncthreads();
  u64* best=(u64*)E; if(t==0) best[0]=0; __syncthreads();
  float bq=0; int bj=0,bw=0;
  for(int z=0;z<12;z++) if(wm>>z&1){ const int w=W[z]; const float dm=dmin1*w;
    for(int j=t;j<nb;j+=BS){ float n=S[j+w].x-S[j].x, d=S[j+w].y-S[j].y; if(n<0&&d>dm){ float q=n*n/d; if(q>bq){bq=q;bj=j;bw=w;} } } }
  if(bq>0) atomicMax(best,((u64)__float_as_uint(bq)<<32)|((u64)bw<<24)|(u64)bj);
  __syncthreads(); if(t==0) OUT[i]=best[0];
}'''
FM=dict(fastmath=True,nogil=True,boundscheck=False,error_model='numpy',cache=False)
@njit(**FM)
def _grid(lnpmax,lnpmin,R1,Tb,eps,dt,maxn):
    """trial periods from long to short: neighbouring clocks drift apart by eps of a transit over the whole data set"""
    nt=4000; h=(lnpmin-lnpmax)/nt; cum=np.zeros(nt+1); prev=0.0
    for k in range(nt+1):
        P=math.exp(lnpmax+h*k); a=R1*P**(-2.0/3.0); a=min(a,1.0); v=Tb/(eps*P/math.pi*math.asin(a))
        if k: cum[k]=cum[k-1]+0.5*(v+prev)*abs(h)
        prev=v
    n=min(int(cum[nt])+1,maxn); P=np.zeros(n); PP=np.zeros(n,np.int64); NB=np.zeros(n,np.int32); WM=np.zeros(n,np.int32); LP=np.zeros(n,np.float32); k=0; two32=4294967296.0
    WDs=(2,3,4,5,6,8,10,12,14,16,20,24)
    for i in range(n):
        while k<nt-1 and cum[k+1]<i: k+=1
        lp=lnpmax+h*(k+(i-cum[k])/(cum[k+1]-cum[k])); p=math.exp(lp); P[i]=p; LP[i]=lp; PP[i]=int(p/dt*two32+0.5); NB[i]=int(math.ceil(p/dt))
        a=min(R1*p**(-2.0/3.0),1.0); T=p/math.pi*math.asin(a)/dt; lo=0.42*T; hi=1.12*T+0.6; m=0
        for z in range(12):
            if WDs[z]>=lo and WDs[z]<=hi: m|=1<<z
        if m==0: m=1
        WM[i]=m
    return P,PP,NB,WM,LP
@njit(**FM)
def _merge(OUT,LP,lp0,lpr,ngrp,gq,gi,tag):
    """best trial of each of the ngrp period groups"""
    for i in range(OUT.shape[0]):
        o=OUT[i]
        if o==0: continue
        g=int((LP[i]-lp0)/lpr*ngrp); g=0 if g<0 else (ngrp-1 if g>=ngrp else g); h=o>>np.uint64(32)
        if h>gq[g]: gq[g]=h; gi[g]=i+tag
@njit(**FM)
def _rebin(off,ln,num,den):
    nc=len(off); l2=np.zeros(nc,np.int32); o2=np.zeros(nc,np.int32); t=0
    for c in range(nc): l2[c]=(ln[c]+1)//2; o2[c]=t; t+=l2[c]
    out=np.zeros((t,2),np.float32)
    for c in range(nc):
        for i in range(ln[c]): k=o2[c]+i//2; out[k,0]+=num[off[c]+i]; out[k,1]+=den[off[c]+i]
    return o2,l2,out
class Gpu:
    def __init__(s,load=1.2e10):
        s.k=cp.RawKernel(SRC,'fold',options=('-std=c++14',)); s.load=load; s.steps=0; s.n=0
    def _go(s,dat,off,ln,A,PP,NB,WM,dmin1):
        n=len(PP); nch=len(off); d=cp.asarray(dat); o=cp.asarray(off); l=cp.asarray(ln); a=cp.asarray(A); p=cp.asarray(PP); b=cp.asarray(NB); w=cp.asarray(WM); out=cp.zeros(n,'u8'); npt=int(ln.sum()); mx=max(2000,int(s.load/max(npt,1))); i=0
        cut=[(np.searchsorted(-NB,-lim),bs) for lim,bs in ((256,256),(96,128),(0,64))]   # periods run from long to short: fewer bins need fewer threads
        for end,bs in cut:
            end=int(end)
            while i<end:
                m=min(mx,end-i); sh=nch*24+bs*8+(int(NB[i])+26)*8; s.k((m,),(bs,),(d,o,l,a,np.int32(nch),p,b,w,np.int32(i),np.float32(dmin1),out),shared_mem=int(sh)); i+=m
                cp.cuda.get_current_stream().synchronize()
        s.steps+=n*npt; s.n+=n; return cp.asnumpy(out)
    def search(s,st,pmin=.2,pmax=400.,eps=.7,mintr=2.6,ngrp=3600):
        """periods up to 38 d on the fine grid, 38-76 d on cells twice as long, and so on: cells of 39 min to 152 d, 78 min to 304 d, 157 min beyond"""
        pmax=min(pmax,max(3.,(st.tmax-st.tmin)/2.2)); key=(pmin,pmax,eps); lp0=math.log(pmin); lpr=math.log(pmax/pmin); T32=4294967296.0
        if getattr(st,'_key',None)!=key:
            st._key=key; st._g=[]; lo=pmin
            for f,hi in ((1,PSPLIT),(2,2*PSPLIT),(4,4*PSPLIT),(8,8*PSPLIT),(16,16*PSPLIT)):
                if pmax>lo*1.001: st._g.append((f,_grid(math.log(min(pmax,hi)),math.log(lo),st.R1,st.Tb,eps,f*DT,2000000)))
                lo=hi
        gq=np.zeros(ngrp,'u8'); gi=np.full(ngrp,-1,'i8'); npd=0; O=[]; off,ln,num,den=st.off,st.len,st.num,st.den; d=np.stack([num,den],1)
        for z,(f,(P1,PP,NB,WM,LP)) in enumerate(st._g):
            if z: off,ln,d=_rebin(off,ln,np.ascontiguousarray(d[:,0]),np.ascontiguousarray(d[:,1]))
            A=np.floor((st.tref-(st.t0+.5*(f-1)*DT))/(f*DT)*T32+0.5).astype('i8')+(1<<31); o=s._go(d,off,ln,A,PP,NB,WM,f*mintr*st.wtyp); O.append(o); _merge(o,LP,lp0,lpr,ngrp,gq,gi,z*10**7); npd+=len(P1)
        gP=np.zeros(ngrp); gT=np.zeros(ngrp); gW=np.zeros(ngrp); q=np.frombuffer((gq.astype('u4')).tobytes(),'f4'); gS=np.sqrt(q).astype('f4')
        for z,(f,(P1,PP,NB,WM,LP)) in enumerate(st._g):
            m=(gi>=z*10**7)&(gi<(z+1)*10**7)
            if not m.any(): continue
            v=O[z][gi[m]-z*10**7]; w=((v>>np.uint64(24))&np.uint64(255)).astype(int); j=(v&np.uint64(0xffffff)).astype(int); gP[m]=P1[gi[m]-z*10**7]; gW[m]=w*f; gT[m]=st.tref+(j+0.5*(w-1))*DT*f
        return gS,gP,gT,gW,None,npd
