import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import numpy as np, k2lc as K, k2pipe as G
KN={'K2-3':(201367065,[1],0.56,0.60,[10.05449,24.6467,44.5598]),'K2-18':(201912552,[1],0.44,0.44,[32.94]),'K2-9':(201465501,[1],0.31,0.30,[18.4498]),'K2-72':(206209135,[3],0.33,0.27,[5.577212,15.189034,7.760178,24.158868]),'K2-146':(211924657,[5,16,18],0.33,0.33,[2.6446,4.00498]),
'K2-155':(210897587,[13],0.54,0.55,[6.34365,13.85,40.6835]),'K2-288B':(210693462,[4],0.32,0.33,[31.393463]),'K2-315':(249631677,[15],0.196,0.174,[3.1443189]),'K2-415':(211414619,[5,16,18],0.197,0.164,[4.0179694]),'TRAPPIST-1':(246199087,[12],0.119,0.09,[1.510826,2.421937,4.049219,6.101013,9.20754,12.352446,18.772866])}
def ev(e,c):
    a,h0,h1=K.everest(e,c)
    if a is None: return None
    t=a['TIME'].astype('f8'); f=a['FLUX'].astype('f8'); q=a['QUALITY'].astype('i8'); cad=a['CADN'].astype('i8'); bad=(q&(1|2|4|8|16|32|64|256|512|1024|2048|(1<<16)|(1<<20)|(1<<22)|(1<<23)))!=0
    return cad,t,f,np.isfinite(t)&np.isfinite(f)&~bad
def sf(e,c):
    a,h0,h1=K.k2sff(e,c)
    if a is None: return None
    t=a['T'].astype('f8'); f=a['FCOR'].astype('f8'); return a['CADENCENO'].astype('i8'),t,f,np.isfinite(t)&np.isfinite(f)&(a['MOVING']<0.5)
def grid(x):
    cad,t,f,ok=x; i=cad-cad.min(); n=i.max()+1; T=np.full(n,np.nan);F=np.zeros(n);O=np.zeros(n,bool); T[i]=t;F[i]=f;O[i]=ok; m=np.median(F[O]); return T,F/m-1,O,m
if __name__=='__main__':
    for nm,(e,cs,R,M,PP) in KN.items():
        for src,fn in (('ev',ev),('sf',sf)):
            TT=[];RR=[];WW=[];inf=[]
            for c in cs:
                x=fn(e,c)
                if x is None: continue
                T,F,O,m=grid(x); km=max(0.5,3*G.T14(40.,G.rho_R1(R,M))); rc,r,w,info=G.clean(F,O,km); inf.append([round(float(z),5) for z in info[:4]]+[rc]); TT.append(T);RR.append(r);WW.append(w)
            if not TT: print(nm,src,'none'); continue
            for sgn in (1,):
                S=G.LCurve(np.concatenate(TT),np.concatenate(RR)*sgn,np.concatenate(WW),R,M); t0=time.time(); g=S.search(pmax=min(45,S.Tb/2)); dt=time.time()-t0
                out=[]
                for i in G.peaks(g[0],g[1],6): b=S.refine(g[1][i],g[2][i],float(g[3][i])); st=S.stats(b[1],b[2],b[3]); out.append(f"{b[1]:.4f}:{st['S']:.1f}/{st['ntr']}/{st['chi']:.1f}")
                kn=[]
                for P in PP:
                    if P>S.Tb: continue
                    j=np.argmin(abs(np.log(g[1]/P))); jj=max(range(max(0,j-3),min(len(g[1]),j+4)),key=lambda q:g[0][q]); kn.append(f'{P:.3f}->{g[0][jj]:.1f}')
                print(nm,src,sgn,inf,f'n={S.n} rn={S.rv[2]:.2f},{S.rv[6]:.2f} nper={S.nper} {dt:.2f}s','| top',' '.join(out),'| known',' '.join(kn),flush=True)
