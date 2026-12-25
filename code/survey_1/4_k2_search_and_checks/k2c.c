// k2c.c - Marion Survey, K2 and Kepler lane: fast folding search and ephemeris refinement. Plain C99, thread-safe, no system calls.
// Linux:    gcc -O3 -march=native -ffast-math -shared -fPIC -o k2c.so k2c.c -lm
// Windows:  zig cc -O3 -mcpu=x86_64_v3 -ffast-math -shared -target x86_64-windows-gnu -o k2c.dll k2c.c
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifdef _WIN32
#include <malloc.h>
#define API __declspec(dllexport)
#define AALLOC(n) _aligned_malloc((n),64)
#define AFREE(p) _aligned_free(p)
#else
#define API __attribute__((visibility("default")))
#define AALLOC(n) aligned_alloc(64,((n)+63)/64*64)
#define AFREE(p) free(p)
#endif
#define R_ __restrict
static float kth(float*a,int n,int k){ int l=0,r=n-1; while(l<r){ float x=a[k]; int i=l,j=r; do{ while(a[i]<x)i++; while(x<a[j])j--; if(i<=j){float t=a[i];a[i]=a[j];a[j]=t;i++;j--;} }while(i<=j); if(j<k)l=i; if(k<i)r=j; } return a[k]; }
// transit of length T seen with exposure e: overlap at offset d (days)
static float tmpl(float d,float T,float e){ d=fabsf(d); float hi=0.5f*(T+e), lo=0.5f*fabsf(T-e), top=T<e?T/e:1.f; if(d>=hi)return 0; if(d<=lo)return top; return top*(hi-d)/(hi-lo); }
// single-event series; returns its robust scatter. tmp: work array of n floats
API float ses(int n,const double*t,const float*num,const float*den,float du,float e,float*out,float*tmp){
  int k=0,a=0; float H=0.5f*(du+e); for(int i=0;i<n;i++){ out[i]=0; if(den[i]<=0)continue; while(a<n&&t[a]<t[i]-H)a++; double N=0,D=0; for(int j=a;j<n&&t[j]<=t[i]+H;j++) if(den[j]>0){ float q=tmpl((float)(t[j]-t[i]),du,e); N+=q*num[j]; D+=q*q*den[j]; } if(D>0){ out[i]=(float)(-N/sqrt(D)); tmp[k++]=fabsf(out[i]); } } if(k<50)return 1; return 1.4826f*kth(tmp,k,k/2);
}
static int lower(const double*t,int n,int a,double lo){ if(a<n&&t[a]<lo){ int st=1,b=a; while(b+st<n&&t[b+st]<lo){b+=st;st<<=1;} int e=b+st<n?b+st:n; while(b+1<e){int q=(b+e)>>1; if(t[q]<lo)b=q; else e=q;} a=b+1; } return a; }
API int events(int n,const double*t,const float*num,const float*den,double P,double T0,float du,float e,int maxev,int*cyc,double*evN,double*evD,int*evc){
  int ne=0,a=0; float H=0.5f*(du+e); int m0=(int)ceil((t[0]-H-T0)/P), m1=(int)floor((t[n-1]+H-T0)/P); for(int m=m0;m<=m1;m++){ double tc=T0+m*P; a=lower(t,n,a,tc-H); double N=0,D=0; int c=0; for(int j=a;j<n&&t[j]<=tc+H;j++) if(den[j]>0){ float q=tmpl((float)(t[j]-tc),du,e); if(q>0){N+=q*num[j];D+=q*q*den[j]; if(q>0.3f)c++;} } if(D>0&&ne<maxev){cyc[ne]=m;evN[ne]=N;evD[ne]=D;evc[ne]=c;ne++;} } return ne;
}
// S/N on a grid of periods and epochs
API void refine(int n,const double*t,const float*num,const float*den,int nP,const double*P,int nT,const double*T0,float du,float e,float*out){
  float H=0.5f*(du+e); for(int i=0;i<nP;i++)for(int j=0;j<nT;j++){ double N=0,D=0; int a=0; int m0=(int)ceil((t[0]-H-T0[j])/P[i]), m1=(int)floor((t[n-1]+H-T0[j])/P[i]); for(int m=m0;m<=m1;m++){ double tc=T0[j]+m*P[i]; a=lower(t,n,a,tc-H); for(int k=a;k<n&&t[k]<=tc+H;k++) if(den[k]>0){ float q=tmpl((float)(t[k]-tc),du,e); if(q>0){N+=q*num[k];D+=q*q*den[k];} } } out[i*nT+j]=D>0?(float)(-N/sqrt(D)):0; }
}
static void addshift(const float*R_ a,const float*R_ b,int sh,int p,float*R_ o){ sh%=p; if(sh<0)sh+=p; int k=p-sh; for(int i=0;i<k;i++)o[i]=a[i]+b[i+sh]; const float*R_ b2=b-k; for(int i=k;i<p;i++)o[i]=a[i]+b2[i]; }
static void ffa_rec(const float*in,int m,int p,float*out,float*tmp){
  if(m==1){ memcpy(out,in,p*sizeof(float)); return; }
  int mh=m>>1,mt=m-mh; if(m==2){ addshift(in,in+p,0,p,out); addshift(in,in+p,1,p,out+p); return; }
  ffa_rec(in,mh,p,tmp,out); ffa_rec(in+(size_t)mh*p,mt,p,tmp+(size_t)mh*p,out+(size_t)mh*p); double kh=(mh-1.0)/(m-1.0),kt=(mt-1.0)/(m-1.0);
  for(int s=0;s<m;s++){ int h=(int)(kh*s+0.5),t=(int)(kt*s+0.5); addshift(tmp+(size_t)h*p,tmp+(size_t)(mh+t)*p,s-t,p,out+(size_t)s*p); }
}
static void conv(const float*R_ in,const float*t,int W,int p,float*R_ o){ int k=0; while(k<W&&t[k]<=0)k++; int e=W; while(e>k&&t[e-1]<=0)e--;
  for(;k+4<=e;k+=4){ const float a=t[k],b=t[k+1],c=t[k+2],d=t[k+3]; const float*R_ x=in+k; for(int j=0;j<p;j++) o[j]+=a*x[j]+b*x[j+1]+c*x[j+2]+d*x[j+3]; }
  for(;k+2<=e;k+=2){ const float a=t[k],b=t[k+1]; const float*R_ x=in+k; for(int j=0;j<p;j++) o[j]+=a*x[j]+b*x[j+1]; }
  for(;k<e;k++){ const float a=t[k]; const float*R_ x=in+k; for(int j=0;j<p;j++) o[j]+=a*x[j]; } }
// fast folding search. num/den: sums of w*r and w on a uniform grid of N steps of dt days. best S/N^2 (before the square root) per log-period group
API int ffa_search(int N,const float*num,const float*den,double dt,double pmin,double pmax,double R1,double e,int nfd,const float*fd,int nrn,const float*rnd,const float*rnv,int ngrp,double gmin,double gmax,float mincov,float*gS,double*gP,double*gT,float*gW,float*gD){
  int p0=(int)floor(pmin/dt),p1=(int)ceil(pmax/dt); size_t cap=(size_t)N+2*(size_t)p1+64; float*B=(float*)AALLOC((cap*6+4*((size_t)p1+512))*sizeof(float)); if(!B)return -1; float*a=B,*b=a+cap,*c=b+cap,*d=c+cap,*A2=d+cap,*C2=A2+cap,*S1=C2+cap,*S2=S1+p1+512,*Q1=S2+p1+512,*Q2=Q1+p1+512; double lp0=log(gmin),lpr=log(gmax/gmin); float T[256],T2[256]; double TD=0; for(int i=0;i<N;i++)TD+=den[i];
  for(int p=p0;p<p1;p++){ int m=(N+p-1)/p; if(m<2)break; size_t L=(size_t)m*p; memcpy(a,num,N*sizeof(float)); memset(a+N,0,(L-N)*sizeof(float)); memcpy(b,den,N*sizeof(float)); memset(b+N,0,(L-N)*sizeof(float)); ffa_rec(a,m,p,c,A2); ffa_rec(b,m,p,d,C2);
    double Pm=p*dt,arg=R1*pow(Pm,-2.0/3.0); if(arg>1)arg=1; double T14=Pm/M_PI*asin(arg);
    for(int q=0;q<nfd;q++){ float du=(float)(fd[q]*T14); if(du<0.012f)du=0.012f; int H=(int)ceil(0.5*(du+e)/dt-0.5); if(H<1)H=1; int W=2*H+1; if(W>=p||W>250)continue; double sT2=0; for(int k=0;k<W;k++){T[k]=tmpl((float)((k-H)*dt),du,(float)e);T2[k]=T[k]*T[k];sT2+=T2[k];}
      float rn=1; if(nrn>1){ float x=(logf(du)-logf(rnd[0]))/(logf(rnd[nrn-1])-logf(rnd[0]))*(nrn-1); if(x<0)x=0; if(x>nrn-1.001f)x=nrn-1.001f; int k=(int)x; rn=rnv[k]+(x-k)*(rnv[k+1]-rnv[k]); } float irn=1/(rn*rn);
      for(int s=0;s<m;s++){ double P=(p+s/(m-1.0))*dt; if(P<pmin||P>=pmax)continue; int g=(int)((log(P)-lp0)/lpr*ngrp); if(g<0||g>=ngrp)continue; const float*n1=c+(size_t)s*p,*d1=d+(size_t)s*p; memcpy(Q1,n1,p*sizeof(float)); memcpy(Q1+p,n1,W*sizeof(float)); memcpy(Q2,d1,p*sizeof(float)); memcpy(Q2+p,d1,W*sizeof(float)); memset(S1,0,p*sizeof(float)); memset(S2,0,p*sizeof(float)); conv(Q1,T,W,p,S1); conv(Q2,T2,W,p,S2);
        float dmin=(float)(mincov*TD*sT2/p),mx=0,th=gS[g]/irn; int any=0; for(int j=0;j<p;j++) any|=(S1[j]<0)&(S2[j]>dmin)&(S1[j]*S1[j]>th*S2[j]); if(!any)continue; for(int j=0;j<p;j++){ float v=(S1[j]<0&&S2[j]>dmin)?S1[j]*S1[j]/S2[j]:0; mx=mx>v?mx:v; } mx*=irn;
        if(mx>gS[g]){ gS[g]=mx; for(int j=0;j<p;j++) if(S1[j]<0&&S2[j]>dmin&&S1[j]*S1[j]/S2[j]*irn>=mx*0.999999f){ gP[g]=P; gT[g]=(j+H+0.5)*dt; gW[g]=du; gD[g]=-S1[j]/S2[j]; break; } } } }
  }
  AFREE(B); return 0;
}
