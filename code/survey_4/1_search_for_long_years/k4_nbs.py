# Marion Survey: coherent multi-year box search, numba version (runs on any computer)
import numpy as np, numba as nb, glob, os, math
from numba import njit
DT=0.0204335981/3; REARTH=0.0091577
WD=(2,3,4,5,6,8,10,12,14,16,20,24)
FM=dict(fastmath=True,nogil=True,boundscheck=False,error_model='numpy',cache=False)


@njit(**FM)
def t14(P,R1):
    a=R1*P**(-2.0/3.0)
    if a>1: a=1.0
    return P/math.pi*math.asin(a)

@njit(inline='always',**FM)
def _acc(a,b):
    for j in range(a.shape[0]): a[j]+=b[j]

@njit(**FM)
def addto(sn,sd,num,den,s,j0,j1):
    _acc(sn[j0:j1],num[s+j0:s+j1]); _acc(sd[j0:j1],den[s+j0:s+j1])

@njit(**FM)
def evalw(n,d,nb_,dmin):
    a=n[:nb_]; b=d[:nb_]; mx=np.float32(0); z=np.float32(0); tiny=np.float32(1e-20)
    for j in range(a.shape[0]):
        q=a[j]*a[j]/(b[j]+tiny); q=q if a[j]<z else z; q=q if b[j]>dmin else z
        mx=max(mx,q)
    return mx

@njit(**FM)
def add2(o,a,b,sh,m):
    oo=o[:m]; aa=a[:m]; bb=b[sh:sh+m]
    for j in range(oo.shape[0]): oo[j]=aa[j]+bb[j]

@njit(**FM)
def search(off,ln,t0,num,den,dt,pmin,pmax,R1,eps,tref,Tb,wtyp,mintr,ngrp):
    N=int(math.ceil(pmax/dt))+300; nch=len(off)
    sn=np.zeros(N,np.float32); sd=np.zeros(N,np.float32); An=np.zeros(N,np.float32); Ad=np.zeros(N,np.float32); Bn=np.zeros(N,np.float32); Bd=np.zeros(N,np.float32); Cn=np.zeros(N,np.float32); Cd=np.zeros(N,np.float32)
    gS=np.zeros(ngrp,np.float32); gP=np.zeros(ngrp); gT=np.zeros(ngrp); gW=np.zeros(ngrp,np.int32); gD=np.zeros(ngrp,np.float32)
    lp0=math.log(pmin); lpr=math.log(pmax/pmin); f=1/pmax; f1=1/pmin; npd=0
    while f<f1:
        P=1/f; T=t14(P,R1); nb_=int(math.ceil(P/dt)); p=P/dt
        sn[:nb_+80]=0; sd[:nb_+80]=0; npd+=1
        for c in range(nch):
            a=(tref-t0[c])/dt; n=ln[c]; m0=int(math.floor(-a/p))-1; m1=int(math.ceil((n-a)/p)); o=off[c]
            for m in range(m0,m1+1):
                s=int(math.floor(a+m*p+0.5)); j0=-s if s<0 else 0; j1=n-s if n-s<nb_ else nb_
                if j1>j0: addto(sn,sd,num,den,o+s,j0,j1)
        for j in range(72): sn[nb_+j]=sn[j%nb_]; sd[nb_+j]=sd[j%nb_]
        wlo=0.42*T/dt; whi=1.12*T/dt+0.6; g=int((math.log(P)-lp0)/lpr*ngrp); g=0 if g<0 else (ngrp-1 if g>=ngrp else g)
        bq=gS[g]; M=nb_+48; best=0
        for k in range(12):
            w=WD[k]
            if w>whi: break
            # build running sums of width w
            if w==2: add2(An,sn,sn,1,M); add2(Ad,sd,sd,1,M); X,Y=An,Ad                     # A=2
            elif w==3: add2(Bn,An,sn,2,M); add2(Bd,Ad,sd,2,M); X,Y=Bn,Bd                   # B=3
            elif w==4: add2(Cn,An,An,2,M-4); add2(Cd,Ad,Ad,2,M-4); X,Y=Cn,Cd               # C=4
            elif w==5: add2(An,Cn,sn,4,nb_+20); add2(Ad,Cd,sd,4,nb_+20); X,Y=An,Ad
            elif w==6: add2(An,Bn,Bn,3,M-8); add2(Ad,Bd,Bd,3,M-8); X,Y=An,Ad               # A=6
            elif w==8: add2(Bn,Cn,Cn,4,M-10); add2(Bd,Cd,Cd,4,M-10); X,Y=Bn,Bd             # B=8
            elif w==10: add2(Cn,Bn,sn,8,nb_); add2(Cn,Cn,sn,9,nb_); add2(Cd,Bd,sd,8,nb_); add2(Cd,Cd,sd,9,nb_); X,Y=Cn,Cd
            elif w==12: add2(Cn,An,An,6,nb_); add2(Cd,Ad,Ad,6,nb_); X,Y=Cn,Cd
            elif w==14: add2(Cn,Bn,An,8,nb_); add2(Cd,Bd,Ad,8,nb_); X,Y=Cn,Cd
            elif w==16: add2(Cn,Bn,Bn,8,nb_); add2(Cd,Bd,Bd,8,nb_); X,Y=Cn,Cd
            elif w==20: add2(Cn,Bn,An,8,nb_); add2(Cn,Cn,An,14,nb_); add2(Cd,Bd,Ad,8,nb_); add2(Cd,Cd,Ad,14,nb_); X,Y=Cn,Cd
            else: add2(Cn,Bn,Bn,8,nb_); add2(Cn,Cn,Bn,16,nb_); add2(Cd,Bd,Bd,8,nb_); add2(Cd,Cd,Bd,16,nb_); X,Y=Cn,Cd
            if w<wlo: continue
            dm=np.float32(mintr*wtyp*w); q=evalw(X,Y,nb_,dm)
            if q>bq:
                bq=q; jb=0
                for j in range(nb_):
                    if X[j]<0 and Y[j]>dm and X[j]*X[j]/Y[j]>=q*0.99999: jb=j; break
                gS[g]=q; gP[g]=P; gT[g]=tref+(jb+0.5*(w-1))*dt; gW[g]=w; gD[g]=-X[jb]/Y[jb]
        f+=eps*T/(P*Tb)
    return np.sqrt(gS),gP,gT,gW,gD,npd

@njit(**FM)
def events(off,ln,t0,num,den,dt,P,T0,dur,maxev=20000):
    cyc=np.zeros(maxev,np.int32); eN=np.zeros(maxev); eD=np.zeros(maxev); ech=np.zeros(maxev,np.int32); ne=0
    for c in range(len(off)):
        n=ln[c]; a=t0[c]; b=a+n*dt; m0=int(math.ceil((a-dur-T0)/P)); m1=int(math.floor((b+dur-T0)/P))
        for m in range(m0,m1+1):
            tc=T0+m*P; i0=int(math.ceil((tc-dur/2-a)/dt-1e-9)); i1=int(math.floor((tc+dur/2-a)/dt+1e-9)); N=0.0; D=0.0
            for i in range(max(0,i0),min(i1,n-1)+1): N+=num[off[c]+i]; D+=den[off[c]+i]
            if D>0 and ne<maxev: cyc[ne]=m; eN[ne]=N; eD[ne]=D; ech[ne]=c; ne+=1
    return cyc[:ne],eN[:ne],eD[:ne],ech[:ne]

@njit(**FM)
def refgrid(off,ln,t0,num,den,dt,Ps,Ts,dur):
    out=np.zeros((len(Ps),len(Ts)),np.float32)
    for i in range(len(Ps)):
        for j in range(len(Ts)):
            P=Ps[i]; T0=Ts[j]; N=0.0; D=0.0
            for c in range(len(off)):
                n=ln[c]; a=t0[c]; b=a+n*dt; m0=int(math.ceil((a-dur-T0)/P)); m1=int(math.floor((b+dur-T0)/P)); o=off[c]
                for m in range(m0,m1+1):
                    tc=T0+m*P; i0=int(math.ceil((tc-dur/2-a)/dt-1e-9)); i1=int(math.floor((tc+dur/2-a)/dt+1e-9))
                    for k in range(max(0,i0),min(i1,n-1)+1): N+=num[o+k]; D+=den[o+k]
            out[i,j]=-N/math.sqrt(D) if D>0 else 0.0
    return out

@njit(**FM)
def ses(off,ln,num,den,w,dmin):
    """single-event significance of a box of w steps, moved by w/2"""
    m=0; tot=0
    st=max(1,w//2)
    for c in range(len(off)): tot+=ln[c]//st+2
    es=np.zeros(tot,np.float32); ci=np.zeros(tot,np.int32); ii=np.zeros(tot,np.int32)
    for c in range(len(off)):
        i=0
        while i+w<=ln[c]:
            N=0.0; D=0.0
            for k in range(off[c]+i,off[c]+i+w): N+=num[k]; D+=den[k]
            if D>dmin: es[m]=-N/math.sqrt(D); ci[m]=c; ii[m]=i; m+=1
            i+=st
    return es[:m],ci[:m],ii[:m]

def rho_R1(R,M,k=0.06): return R*(1+k)/(4.2083*M**(1/3.))

class Star:
    def __init__(s,pieces,R,M,dmax_re=3.6,sign=1.0,inject=None,scramble=None):
        """pieces: (t0,dt,n,res,sig); sig<=0 marks a bad step"""
        s.R,s.M=R,M; s.R1=rho_R1(R,M); Dm=(dmax_re*REARTH/R)**2; off=[];ln=[];t0=[];N=[];Dn=[];o=0
        for (a,dt,n,res,sig) in pieces:
            r=res.astype('f4')*sign; g=sig>0
            if g.sum()<100: continue
            if inject is not None: r=r+inject(a+np.arange(n)*dt,dt)
            w=np.where(g,1/np.maximum(sig.astype('f4'),1e-7)**2,0).astype('f4'); bad=g&(r<-(Dm+4*sig)); w[bad]=0
            m=float((r*w).sum()/w.sum()); r=r-m
            if scramble is not None:   # shuffle blocks of 0.8 to 1.6 days inside the sector: keeps the noise, breaks any clock
                rg=np.random.default_rng(scramble+int(a*10)); cuts=[0]
                while cuts[-1]<n: cuts.append(min(n,cuts[-1]+int(rg.uniform(.8,1.6)/dt)))
                blk=[np.arange(u,v) for u,v in zip(cuts[:-1],cuts[1:])]; order=rg.permutation(len(blk)); ix=np.concatenate([blk[j] if rg.random()<.5 else blk[j][::-1] for j in order]); r=r[ix]; w=w[ix]
            if dt>0.015: q=np.repeat(w/3,3); f=np.repeat(r,3); a0=a-DT; nn=3*n
            else: q=w; f=r; a0=a; nn=n
            N.append((q*f).astype('f4')); Dn.append(q.astype('f4')); off.append(o); ln.append(nn); t0.append(a0); o+=nn
        s.nch=len(off)
        if not s.nch: return
        s.off=np.array(off,'i4'); s.len=np.array(ln,'i4'); s.t0=np.array(t0,'f8'); s.num=np.ascontiguousarray(np.concatenate(N),'f4'); s.den=np.ascontiguousarray(np.concatenate(Dn),'f4')
        s.tmin=s.t0.min(); s.tmax=(s.t0+s.len*DT).max(); s.Tb=max(s.tmax-s.tmin,20.); s.tref=float(np.sort(s.t0)[s.nch//2]); s.wtyp=float(np.median(s.den[s.den>0])); s.ngood=int((s.den>0).sum())
    def a(s): return s.off,s.len,s.t0,s.num,s.den
    def search(s,pmin=0.4,pmax=45.,eps=1.0,mintr=2.6,ngrp=3000): return search(*s.a(),DT,pmin,min(pmax,max(3.,(s.tmax-s.tmin)/2.2)),s.R1,eps,s.tref,s.Tb,s.wtyp,mintr,ngrp)
    def refine(s,P,T0,dur,nit=2):
        best=(0.,P,T0,dur); dP=0.5*dur*P/s.Tb
        for it in range(nit+1):
            for d in ([dur] if it==0 else best[3]*np.array([0.7,1.0,1.4])):
                Pg=best[1]+np.linspace(-1.5,1.5,25)*dP/(3**it); Tg=best[2]+np.linspace(-0.6,0.6,13)*dur/(2**it); out=refgrid(*s.a(),DT,Pg,Tg,float(d)); j=int(out.argmax()); i,k=divmod(j,len(Tg))
                if out[i,k]>best[0]: best=(float(out[i,k]),float(Pg[i]),float(Tg[k]),float(d))
        return best
    def beta(s,dur):
        w=max(2,int(round(dur/DT))); es,_,_=ses(*(s.off,s.len,s.num,s.den),w,0.6*w*s.wtyp)
        if len(es)<50: return 1.0
        m=np.median(es); return max(1.0,float(1.4826*np.median(np.abs(es-m))))
    def stats(s,P,T0,dur):
        c,N,D,ch=events(*s.a(),DT,P,T0,dur)
        if len(D)==0: return None
        N0,D0=N.sum(),D.sum(); S=-N0/np.sqrt(D0); dep=-N0/D0; es=-N/np.sqrt(D); g=D>0.35*np.quantile(D,0.8); k=int(g.sum()); chi=float(np.sum((-N[g]/D[g]-dep)**2*D[g])/max(k-1,1)); j=int(np.argmax(es)); S1=-(N0-N[j])/np.sqrt(max(D0-D[j],1e-30))
        def sub(m): x=D[m].sum(); return (-N[m].sum()/x,1/np.sqrt(x)) if x>0 else (np.nan,np.nan)
        o,eo=sub(c%2==1); e,ee=sub(c%2==0); oe=abs(o-e)/np.hypot(eo,ee) if np.isfinite(o) and np.isfinite(e) else np.nan
        u=np.unique(ch); sS=np.array([-N[ch==q].sum()/np.sqrt(D[ch==q].sum()) for q in u]);
        c2,N2,D2,_=events(*s.a(),DT,P,T0+P/2,dur); S2=-N2.sum()/np.sqrt(D2.sum()) if len(D2) and D2.sum()>0 else 0.
        # split in time: first and second half of the information
        srt=np.argsort(c); cu=np.cumsum(D[srt]); h=srt[:np.searchsorted(cu,D0/2)+1]; mm=np.zeros(len(D),bool); mm[h]=True; h1,e1=sub(mm); h2,e2=sub(~mm)
        return dict(S=float(S),depth=float(dep),ntr=k,chi=chi,S1=float(S1),smax=float(es.max()),oe=float(oe),S2=float(S2),nsec=len(u),npos=int((sS>0).sum()),smaxsec=float(sS.max()),d1=float(h1),e1=float(e1),d2=float(h2),e2=float(e2),jt=float(T0+c[j]*P))
    def mask(s,P,T0,dur,f=0.7):
        for c in range(s.nch):
            t=s.t0[c]+np.arange(s.len[c])*DT; ph=(t-T0+P/2)%P-P/2; m=np.abs(ph)<f*dur+DT/2; a=slice(s.off[c],s.off[c]+s.len[c]); s.num[a][m]=0; s.den[a][m]=0
    def masktime(s,tc,hw):
        for c in range(s.nch):
            t=s.t0[c]+np.arange(s.len[c])*DT; m=np.abs(t-tc)<hw; a=slice(s.off[c],s.off[c]+s.len[c]); s.num[a][m]=0; s.den[a][m]=0

@njit(**FM)
def phasebin(off,ln,t0,num,den,dt,P,T0,nb_):
    N=np.zeros(nb_); D=np.zeros(nb_)
    for c in range(len(off)):
        o=off[c]
        for i in range(ln[c]):
            d=den[o+i]
            if d>0:
                x=(t0[c]+i*dt-T0)/P; x-=math.floor(x); b=int(x*nb_)
                if b>=nb_: b=0
                N[b]+=num[o+i]; D[b]+=d
    return N,D
def harm_power(st,P,T0,K=4,nb_=96):
    """chi-square explained by a smooth wave (K harmonics) at period P"""
    N,D=phasebin(*st.a(),DT,P,T0,nb_); g=D>0; x=(np.arange(nb_)+.5)/nb_*2*np.pi; X=np.stack([f(k*x) for k in range(1,K+1) for f in (np.cos,np.sin)]+[np.ones(nb_)],1)[g]; W=D[g]; A=X.T@(X*W[:,None]); b=X.T@N[g]
    try: return float(b@np.linalg.solve(A+1e-9*np.trace(A)*np.eye(len(A)),b))
    except Exception: return 0.
@njit(**FM)
def _notch(off,ln,t0,num,den,dt,fr,maxlen):
    K=len(fr); m=2*K
    for c in range(len(off)):
        o=off[c]; n=ln[c]; i0=0
        while i0<n:
            i1=min(n,i0+maxlen)
            if n-i1<maxlen//2: i1=n
            A=np.zeros((m,m)); b=np.zeros(m); v=np.zeros(m); cnt=0
            for i in range(i0,i1):
                d=den[o+i]
                if d<=0: continue
                cnt+=1; t=t0[c]+i*dt
                for k in range(K): v[2*k]=math.cos(2*math.pi*fr[k]*t); v[2*k+1]=math.sin(2*math.pi*fr[k]*t)
                y=num[o+i]
                for a in range(m):
                    b[a]+=v[a]*y
                    for q in range(a,m): A[a,q]+=v[a]*v[q]*d
            if cnt>12*m:
                tr=0.0
                for a in range(m):
                    tr+=A[a,a]
                    for q in range(a): A[a,q]=A[q,a]
                for a in range(m): A[a,a]+=1e-6*tr/m
                p=np.linalg.solve(A,b)
                for i in range(i0,i1):
                    d=den[o+i]
                    if d<=0: continue
                    t=t0[c]+i*dt; y=0.0
                    for k in range(K): y+=p[2*k]*math.cos(2*math.pi*fr[k]*t)+p[2*k+1]*math.sin(2*math.pi*fr[k]*t)
                    num[o+i]-=np.float32(y*d)
            i0=i1
def notch(st,P,fmax=9.5):
    f=1/P; fr=np.array([k*f for k in range(1,40) if k*f<=fmax][:10] or [f]); _notch(*st.a(),DT,fr,int(14/DT))

def peaks(gS,gP,n=8,sep=0.004):
    o=np.argsort(-gS)[:400]; out=[]
    for i in o:
        if gS[i]<=0: break
        if all(abs(np.log(gP[i]/gP[j]))>sep for j in out): out.append(i)
        if len(out)>=n: break
    return out

def process(st,pmin=0.4,pmax=45.,maxround=5,smin=6.3,maxnotch=4):
    """rounds of search. a round ends with: a wave from the star itself (removed), a periodic dip (recorded, masked), or a lone deep event (listed, masked)"""
    rec=[]; lone=[]; rot=[]; nper=0; rd=0
    while rd<maxround:
        gS,gP,gT,gW,gD,npd=st.search(pmin=pmin,pmax=pmax); nper+=npd; pk=peaks(gS,gP,6)
        if not pk or gS[pk[0]]<smin: break
        med=np.median(gS); sde=(gS[pk[0]]-med)/(1.4826*np.median(np.abs(gS-med))+1e-9); got=False; first=None; wave=False
        for r,i in enumerate(pk[:4]):
            if gS[i]<smin: break
            b=st.refine(gP[i],gT[i],gW[i]*DT); q=st.stats(b[1],b[2],b[3])
            if q is None: continue
            if b[1]<3.0 and len(rot)<maxnotch:
                H=harm_power(st,b[1],b[2]); q['H']=float(H)
                if H>0.95*q['S']**2 and H>45:
                    rot.append((b[1],float(np.sqrt(H)),q['S'])); notch(st,b[1]); wave=True; break
            elif b[1]<3.0:
                H=harm_power(st,b[1],b[2]); q['H']=float(H)
                if H>0.7*q['S']**2 and H>45: return rec,lone,nper,rot+[(b[1],float(np.sqrt(H)),q['S'])]
            if first is None: first=(b,q)
            lonely=(q['smax']>0.78*q['S'] and q['ntr']<=6) or q['S1']<0.55*q['S'] or q['ntr']<3
            if lonely: continue
            be=st.beta(b[3]); q.update(P=b[1],T0=b[2],dur=b[3],beta=be,sde=float(sde),rank=r,rd=rd,nrot=len(rot),Rp=float(np.sqrt(max(q['depth'],0))*st.R/REARTH),nxt=float(gS[pk[1]]) if len(pk)>1 else 0.)
            if q['S']/be<smin: continue
            rec.append(q); st.mask(b[1],b[2],max(b[3],2*DT)); got=True; break
        if wave: continue
        rd+=1
        if not got:
            if first is None: break
            b,q=first; lone.append((q['jt'],q['smax'],b[3])); st.masktime(q['jt'],1.2*b[3]+DT)
    return rec,lone,nper,rot
