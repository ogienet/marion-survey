// mlib.c - Marion Survey: light-curve cleaning and coherent multi-year box search
// gcc -O3 -march=native -ffast-math -shared -fPIC -o mlib.so mlib.c -lm
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 16384
#ifdef _WIN32
#include <malloc.h>
#define AALLOC(n) _aligned_malloc(n,64)
#define AFREE(p) _aligned_free(p)
#define EXPORT __declspec(dllexport)
#else
#define AALLOC(n) aligned_alloc(64,((n)+63)/64*64)
#define AFREE(p) free(p)
#define EXPORT
#endif
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static float kth(float*a,int n,int k){ int l=0,r=n-1; while(l<r){ float x=a[k]; int i=l,j=r; do{ while(a[i]<x)i++; while(x<a[j])j--; if(i<=j){float t=a[i];a[i]=a[j];a[j]=t;i++;j--;} }while(i<=j); if(j<k)l=i; if(k<i)r=j; } return a[k]; }
static float medf(const float*a,int n,float*tmp){ if(n<1)return 0; memcpy(tmp,a,n*sizeof(float)); return kth(tmp,n,n/2); }

// radix-2 complex FFT, in place, n power of 2
static void fft(float*re,float*im,int n){
  static __thread double *c=0,*s=0; static __thread int nn=0;
  if(nn!=n){ free(c);free(s); c=malloc(n/2*sizeof(double)); s=malloc(n/2*sizeof(double)); for(int i=0;i<n/2;i++){c[i]=cos(2*M_PI*i/n);s[i]=-sin(2*M_PI*i/n);} nn=n; }
  for(int i=1,j=0;i<n;i++){ int b=n>>1; for(;j&b;b>>=1)j^=b; j^=b; if(i<j){float t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;} }
  for(int L=2;L<=n;L<<=1){ int h=L/2,st=n/L; for(int i=0;i<n;i+=L) for(int k=0;k<h;k++){ float wr=c[k*st],wi=s[k*st]; float xr=re[i+k+h]*wr-im[i+k+h]*wi, xi=re[i+k+h]*wi+im[i+k+h]*wr; re[i+k+h]=re[i+k]-xr; im[i+k+h]=im[i+k]-xi; re[i+k]+=xr; im[i+k]+=xi; } }
}

// cubic B-spline least squares with uniform knots on [0,L], mask m, returns model in out (all points). x in units of time (days)
static int spline_ls(int n,const float*x,const float*y,const unsigned char*m,float L,float dk,float*out){
  int nk=(int)ceil(L/dk); if(nk<1)nk=1; float h=L/nk; int nc=nk+3; if(nc>600)return -1;
  static __thread double A[600][4]; static __thread double b[600]; for(int i=0;i<nc;i++){b[i]=0;for(int j=0;j<4;j++)A[i][j]=0;}
  double wsum=0;
  for(int i=0;i<n;i++){ if(!m[i])continue; float u=x[i]/h; int k=(int)u; if(k<0)k=0; if(k>=nk)k=nk-1; float t=u-k; float t2=t*t,t3=t2*t;
    double B[4]={(1-3*t+3*t2-t3)/6,(4-6*t2+3*t3)/6,(1+3*t+3*t2-3*t3)/6,t3/6};
    for(int a=0;a<4;a++){ b[k+a]+=B[a]*y[i]; for(int c=a;c<4;c++) A[k+a][c-a]+=B[a]*B[c]; } wsum+=1; }
  if(wsum<8)return -1;
  // light second-difference penalty keeps gaps finite
  double lam=1e-3*wsum/nc; for(int i=0;i+2<nc;i++){ double d[3]={1,-2,1}; for(int a=0;a<3;a++)for(int c=a;c<3;c++)A[i+a][c-a]+=lam*d[a]*d[c]; }
  for(int i=0;i<nc;i++)A[i][0]+=1e-9*wsum;
  // banded Cholesky
  for(int i=0;i<nc;i++){ for(int j=0;j<4&&i+j<nc;j++){ double s=A[i][j]; for(int k=1;k<4;k++){ if(i-k<0||k+j>3)continue; s-=A[i-k][k]*A[i-k][k+j]; } if(j==0){ if(s<=0)return -1; A[i][0]=sqrt(s);} else A[i][j]=s/A[i][0]; } }
  for(int i=0;i<nc;i++){ double s=b[i]; for(int k=1;k<4;k++) if(i-k>=0) s-=A[i-k][k]*b[i-k]; b[i]=s/A[i][0]; }
  for(int i=nc-1;i>=0;i--){ double s=b[i]; for(int k=1;k<4;k++) if(i+k<nc) s-=A[i][k]*b[i+k]; b[i]=s/A[i][0]; }
  for(int i=0;i<n;i++){ float u=x[i]/h; int k=(int)u; if(k<0)k=0; if(k>=nk)k=nk-1; float t=u-k; float t2=t*t,t3=t2*t;
    out[i]=b[k]*(1-3*t+3*t2-t3)/6+b[k+1]*(4-6*t2+3*t3)/6+b[k+2]*(1+3*t+3*t2-3*t3)/6+b[k+3]*t3/6; }
  return nc;
}

// clean one star-sector. y: flux/median-1 on a uniform grid of n steps of dt days; ok: 1=good. kmin: smallest knot spacing (d)
// out: res (flattened), w (inverse variance, 0=bad); info: [sigma, knot, nsin, amp_removed, ngood, npos_clipped]
EXPORT int clean(int n,const float*yin,const unsigned char*okin,float dt,float kmin,float edge,float*res,float*w,float*info){
  static __thread float y[MAXN],r[MAXN],tmp[MAXN],mod[MAXN],best[MAXN],x[MAXN],re[MAXN],im[MAXN],sl[MAXN]; static __thread unsigned char ok[MAXN],m[MAXN];
  if(n>MAXN)return -1; int ng=0; for(int i=0;i<n;i++){y[i]=yin[i];ok[i]=okin[i]&&isfinite(yin[i]);if(!ok[i])y[i]=0;ng+=ok[i];res[i]=0;w[i]=0;} for(int i=0;i<6;i++)info[i]=0; if(ng<0.15*n||ng<100)return -2;
  int hw=(int)lround(0.045/dt); if(hw<2)hw=2;      // +-1.1 h running median for flare spotting
  // --- flares and single high points
  int k=0; for(int i=0;i<n;i++){ if(!ok[i])continue; int c=0; float a[64]; for(int j=i-hw;j<=i+hw;j++) if(j>=0&&j<n&&ok[j]) a[c++]=y[j]; float md=c>2?kth(a,c,c/2):y[i]; r[i]=y[i]-md; tmp[k++]=fabsf(r[i]); }
  float s0=1.4826f*kth(tmp,k,k/2)*1.08f; if(!(s0>0))return -3; int npos=0;
  for(int i=0;i<n;i++) m[i]=ok[i];
  for(int i=0;i<n;i++) if(m[i]&&r[i]>4*s0){ int ext=r[i]>8*s0?4:1; for(int j=i-1;j<=i+ext;j++) if(j>=0&&j<n&&ok[j]){ok[j]=0;npos++;} }
  // --- segments (gaps > 0.35 d)
  int seg0[64],seg1[64],ns=0,last=-1; for(int i=0;i<n;i++) if(ok[i]){ if(last<0||(i-last)*dt>0.35f){ if(ns&&last>=0)seg1[ns-1]=last; if(ns>=63)break; seg0[ns++]=i; } last=i; } if(ns)seg1[ns-1]=last;
  // --- remove strong short-period sinusoids (fast rotators)
  int nf=8192; if(n>nf)nf=16384; int nsin=0; float amprem=0;
  for(int it=0;it<12;it++){
    // subtract slow spline (0.9 d knots) before looking for power
    for(int s=0;s<ns;s++){ int a=seg0[s],L=seg1[s]-a+1; for(int i=0;i<L;i++)x[i]=i*dt; if(spline_ls(L,x,y+a,ok+a,(L-1)*dt+1e-4f,0.9f,sl+a)<0) for(int i=0;i<L;i++)sl[a+i]=0; }
    memset(re,0,sizeof(re)); memset(im,0,sizeof(im)); int no=0; double v=0; for(int s=0;s<ns;s++)for(int i=seg0[s];i<=seg1[s];i++) if(ok[i]){ float q=y[i]-sl[i]; if(fabsf(q)>12*s0+0.3f)q=0; re[i]=q; no++; v+=q*q; }
    if(no<100)break; fft(re,im,nf); int k0=(int)(0.65f*nf*dt), k1=(int)(16.f*nf*dt); if(k1>nf/2-1)k1=nf/2-1; int c=0; float pk=0;int kp=0; for(int i=k0;i<=k1;i++){ float a=2*sqrtf(re[i]*re[i]+im[i]*im[i])/no; tmp[c++]=a; if(a>pk){pk=a;kp=i;} }
    float med=kth(tmp,c,c/2)/1.177f; if(pk<6.5f*med||pk<0.7f*s0)break;
    double f0=kp/(nf*dt),bf=f0,bp=-1,bc=0,bs=0; for(int q=-6;q<=6;q++){ double f=f0+q/(12.0*nf*dt)*1.2; double scc=0,sss=0,scs=0,yc=0,ysn=0; double dph=2*M_PI*f*dt; double cd=cos(dph),sd=sin(dph),cr=1,sr=0; for(int i=0;i<n;i++){ if(ok[i]){ double q2=y[i]-sl[i]; scc+=cr*cr;sss+=sr*sr;scs+=cr*sr;yc+=q2*cr;ysn+=q2*sr; } double t=cr*cd-sr*sd; sr=sr*cd+cr*sd; cr=t; } double det=scc*sss-scs*scs; if(det<=0)continue; double A=(yc*sss-ysn*scs)/det,B=(ysn*scc-yc*scs)/det; double p=A*yc+B*ysn; if(p>bp){bp=p;bf=f;bc=A;bs=B;} }
    double dph=2*M_PI*bf*dt,cd=cos(dph),sd=sin(dph),cr=1,sr=0; for(int i=0;i<n;i++){ y[i]-=bc*cr+bs*sr; double t=cr*cd-sr*sd; sr=sr*cd+cr*sd; cr=t; } nsin++; amprem+=sqrt(bc*bc+bs*bs);
  }
  // --- robust spline, knot spacing by BIC
  float cand[5]={kmin,kmin*1.6f,kmin*2.6f,kmin*4.2f,0}; float bestbic=1e30f,bestk=0; int nc=4; float s1=s0;
  for(int c=0;c<nc;c++){ double chi=0; int np=0,nn=0;
    for(int s=0;s<ns;s++){ int a=seg0[s],L=seg1[s]-a+1; for(int i=0;i<L;i++){x[i]=i*dt;m[a+i]=ok[a+i];} float sg=s1; int p=0;
      for(int it=0;it<5;it++){ p=spline_ls(L,x,y+a,m+a,(L-1)*dt+1e-4f,cand[c],mod+a); if(p<0){for(int i=0;i<L;i++)mod[a+i]=0;p=0;break;} int cc=0; for(int i=0;i<L;i++) if(ok[a+i]) tmp[cc++]=fabsf(y[a+i]-mod[a+i]); sg=1.4826f*kth(tmp,cc,cc/2); int ch=0; for(int i=0;i<L;i++) if(ok[a+i]){ float q=y[a+i]-mod[a+i]; unsigned char nm=(q>-3.2f*sg&&q<3.5f*sg); if(nm!=m[a+i])ch++; m[a+i]=nm; } if(!ch)break; }
      for(int i=0;i<L;i++) if(ok[a+i]){ float q=(y[a+i]-mod[a+i])/s1; float q2=q*q; if(q2>16)q2=16; chi+=q2; nn++; } np+=p; }
    float bic=nn*log(chi/nn)+np*log((double)nn); if(bic<bestbic){bestbic=bic;bestk=cand[c];memcpy(best,mod,n*sizeof(float));} }
  k=0; for(int s=0;s<ns;s++)for(int i=seg0[s];i<=seg1[s];i++) if(ok[i]){ res[i]=y[i]-best[i]; tmp[k++]=fabsf(res[i]); } if(k<80)return -4; float sg=1.4826f*kth(tmp,k,k/2);
  // --- local noise (running 1 d MAD), edges trimmed
  int hd=(int)(0.5f/dt),step=(int)(0.125f/dt); if(step<1)step=1; ng=0;
  for(int s=0;s<ns;s++) for(int i0=seg0[s];i0<=seg1[s];i0+=step){ int c=0; for(int j=i0-hd;j<=i0+hd;j++) if(j>=seg0[s]&&j<=seg1[s]&&ok[j]) tmp[c++]=fabsf(res[j]); float sl2=c>12?1.4826f*kth(tmp,c,c/2):3*sg; if(sl2<0.85f*sg)sl2=0.85f*sg; for(int i=i0;i<i0+step&&i<=seg1[s];i++) if(ok[i]){ if((i-seg0[s])*dt<edge||(seg1[s]-i)*dt<edge)continue; if(res[i]>4*sl2)continue; w[i]=1/(sl2*sl2); ng++; } }
  info[0]=sg;info[1]=bestk;info[2]=nsin;info[3]=amprem;info[4]=ng;info[5]=npos; return 0;
}

// ---------- coherent search ----------
// chunks: nch pieces, piece k has len[k] steps from off[k] in num/den, first step at time t0[k] (days). num=w*f, den=w
// R1: stellar radius in units of a(1 day), i.e. T14max(P)= P/pi*asin(R1*P^(-2/3))   (R1 already includes planet)
static __thread float *SN=0,*SD=0,*W1n,*W1d,*W2n,*W2d,*W3n,*W3d; static __thread int SZ=0;
static void need(int n){ if(n<=SZ)return; SZ=n+1024; if(SN)AFREE(SN); SN=(float*)AALLOC((size_t)SZ*8*4); SD=SN+SZ; W1n=SD+SZ;W1d=W1n+SZ;W2n=W1d+SZ;W2d=W2n+SZ;W3n=W2d+SZ;W3d=W3n+SZ; }
static inline void stack(int nch,const int*off,const int*len,const double*t0,const float*num,const float*den,double dt,double P,double tref,int nb){
  float*restrict sn=SN;float*restrict sd=SD; memset(sn,0,(nb+80)*sizeof(float)); memset(sd,0,(nb+80)*sizeof(float)); double p=P/dt;
  for(int c=0;c<nch;c++){ double a=(tref-t0[c])/dt; int n=len[c]; int m0=(int)floor((-a)/p)-1, m1=(int)ceil((n-a)/p); const float*N=num+off[c],*D=den+off[c];
    for(int m=m0;m<=m1;m++){ int s=(int)lrint(a+m*p); int j0=s<0?-s:0, j1=n-s<nb?n-s:nb; if(j1<=j0)continue; const float*restrict nn=N+s,*restrict dd=D+s; for(int j=j0;j<j1;j++){sn[j]+=nn[j];sd[j]+=dd[j];} } }
}
static inline float evalw(const float*restrict n,const float*restrict d,int nb,float dmin){ float mx=0; for(int j=0;j<nb;j++){ float q=(n[j]<0&&d[j]>dmin)?n[j]*n[j]/d[j]:0; mx=mx>q?mx:q; } return mx; }
// groups: consecutive trial periods merged into ngrp log-spaced period groups; best kept for each
EXPORT int search(int nch,const int*off,const int*len,const double*t0,const float*num,const float*den,double dt,double pmin,double pmax,double R1,double eps,double tref,double Tb,float wtyp,float mintr,int ngrp,float*gS,double*gP,double*gT,int*gW,float*gD,int*nper){
  need((int)ceil(pmax/dt)+256); for(int g=0;g<ngrp;g++){gS[g]=0;gP[g]=0;gT[g]=0;gW[g]=0;gD[g]=0;}
  static const int WD[12]={2,3,4,5,6,8,10,12,14,16,20,24}; double lp0=log(pmin),lpr=log(pmax/pmin); double f=1/pmax,f1=1/pmin; long np=0;
  while(f<f1){ double P=1/f; double arg=R1*pow(P,-2.0/3.0); if(arg>1)arg=1; double T14=P/M_PI*asin(arg); int nb=(int)ceil(P/dt);
    stack(nch,off,len,t0,num,den,dt,P,tref,nb); np++;
    float*sn=SN,*sd=SD; for(int j=0;j<72;j++){ sn[nb+j]=sn[j%nb]; sd[nb+j]=sd[j%nb]; }
    double wlo=0.42*T14/dt,whi=1.12*T14/dt+0.6; int g=(int)((log(P)-lp0)/lpr*ngrp); if(g<0)g=0;if(g>=ngrp)g=ngrp-1; float bq=gS[g]; int M=nb+48;
    // width-2 and width-4 building blocks
    #define EV(Wd,Na,Da) { float q=evalw(Na,Da,nb,mintr*wtyp*(Wd)); if(q>bq){ bq=q; int jb=0; for(int j=0;j<nb;j++) if(Na[j]<0&&Da[j]>mintr*wtyp*(Wd)&&Na[j]*Na[j]/Da[j]>=q*0.999999f){jb=j;break;} gS[g]=q;gP[g]=P;gT[g]=tref+(jb+0.5*(Wd-1))*dt;gW[g]=Wd;gD[g]=-Na[jb]/Da[jb]; } }
    #define SUM(On,Od,An,Ad,Bn,Bd,sh) for(int j=0;j<M;j++){On[j]=An[j]+Bn[j+sh];Od[j]=Ad[j]+Bd[j+sh];}
    int n2=1; SUM(W1n,W1d,sn,sd,sn,sd,1)                                    // W1 = 2
    if(2>=wlo&&2<=whi) EV(2,W1n,W1d)
    if(whi>=3){ SUM(W2n,W2d,W1n,W1d,sn,sd,2) if(3>=wlo) EV(3,W2n,W2d) }                                      // W2 = 3
    if(whi>=4){ SUM(W3n,W3d,W1n,W1d,W1n,W1d,2) if(4>=wlo) EV(4,W3n,W3d) }                                    // W3 = 4
    if(whi>=5&&5>=wlo){ for(int j=0;j<nb;j++){W1n[j]=W3n[j]+sn[j+4];W1d[j]=W3d[j]+sd[j+4];} EV(5,W1n,W1d) }
    if(whi>=6){ for(int j=0;j<M-8;j++){W1n[j]=W2n[j]+W2n[j+3];W1d[j]=W2d[j]+W2d[j+3];} if(6>=wlo) EV(6,W1n,W1d)   // W1 = 6
      if(whi>=8){ for(int j=0;j<M-8;j++){W2n[j]=W3n[j]+W3n[j+4];W2d[j]=W3d[j]+W3d[j+4];} if(8>=wlo) EV(8,W2n,W2d)  // W2 = 8
        if(whi>=10&&10>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W2n[j]+sn[j+8]+sn[j+9];W3d[j]=W2d[j]+sd[j+8]+sd[j+9];} EV(10,W3n,W3d) }
        if(whi>=12&&12>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W1n[j]+W1n[j+6];W3d[j]=W1d[j]+W1d[j+6];} EV(12,W3n,W3d) }
        if(whi>=14&&14>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W2n[j]+W1n[j+8];W3d[j]=W2d[j]+W1d[j+8];} EV(14,W3n,W3d) }
        if(whi>=16&&16>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W2n[j]+W2n[j+8];W3d[j]=W2d[j]+W2d[j+8];} EV(16,W3n,W3d) }
        if(whi>=20&&20>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W2n[j]+W1n[j+8]+W1n[j+14];W3d[j]=W2d[j]+W1d[j+8]+W1d[j+14];} EV(20,W3n,W3d) }
        if(whi>=24&&24>=wlo){ for(int j=0;j<nb;j++){W3n[j]=W2n[j]+W2n[j+8]+W2n[j+16];W3d[j]=W2d[j]+W2d[j+8]+W2d[j+16];} EV(24,W3n,W3d) } } }
    f+=eps*T14/(P*Tb);
  }
  for(int g=0;g<ngrp;g++) gS[g]=sqrtf(gS[g]); *nper=(int)np; return 0;
}

// per-transit box sums for one ephemeris. returns number of events; ev arrays: cycle, N, D
EXPORT int events(int nch,const int*off,const int*len,const double*t0,const float*num,const float*den,double dt,double P,double T0,double dur,int maxev,int*cyc,double*evN,double*evD,int*evch){
  int ne=0; for(int c=0;c<nch;c++){ int n=len[c]; double a=t0[c],b=t0[c]+n*dt; int m0=(int)ceil((a-dur-T0)/P),m1=(int)floor((b+dur-T0)/P); for(int m=m0;m<=m1;m++){ double tc=T0+m*P; int i0=(int)ceil((tc-dur/2-a)/dt-1e-9),i1=(int)floor((tc+dur/2-a)/dt+1e-9); double N=0,D=0; for(int i=i0<0?0:i0;i<=i1&&i<n;i++){N+=num[off[c]+i];D+=den[off[c]+i];} if(D>0&&ne<maxev){cyc[ne]=m;evN[ne]=N;evD[ne]=D;evch[ne]=c;ne++;} } } return ne;
}
// box SNR on a (P,T0) grid for refinement
EXPORT void refine(int nch,const int*off,const int*len,const double*t0,const float*num,const float*den,double dt,int nP,const double*P,int nT,const double*T0,double dur,float*out){
  static __thread int cyc[20000],ech[20000]; static __thread double eN[20000],eD[20000]; for(int i=0;i<nP;i++)for(int j=0;j<nT;j++){ int ne=events(nch,off,len,t0,num,den,dt,P[i],T0[j],dur,20000,cyc,eN,eD,ech); double N=0,D=0; for(int k=0;k<ne;k++){N+=eN[k];D+=eD[k];} out[i*nT+j]=D>0?-N/sqrt(D):0; }
}
