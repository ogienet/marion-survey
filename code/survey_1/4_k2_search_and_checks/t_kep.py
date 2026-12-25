import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import numpy as np,k2pipe as G,keplc as KL,concurrent.futures as cf
KN={'Kepler-42':(8561063,0.17,0.13,[0.45328509,1.21377060,1.86516909]),'Kepler-445':(9730163,0.21,0.18,[2.984151,4.871229,8.15275]),'Kepler-446':(8733898,0.24,0.22,[1.565409,3.036179,5.148921]),'Kepler-1649':(6444896,0.232,0.198,[8.689099,19.53527]),'Kepler-186':(8120608,0.523,0.544,[3.8867907,7.267302,13.342996,22.407704,129.9441])}
with cf.ThreadPoolExecutor(6) as ex:
    for nm,(k,R,M,PP) in KN.items():
        t0=time.time(); Q=KL.star(k,ex); t1=time.time(); T,F,W,inf=KL.prep(Q,R,M); S=G.LCurve(np.concatenate(T),np.concatenate(F),np.concatenate(W),R,M); t2=time.time(); g=G.ffa(S,pmax=60.); t3=time.time(); out=[]
        for i in G.peaks(g[0],g[1],8): b=S.refine(g[1][i],g[2][i],float(g[3][i])); st=S.stats(b[1],b[2],b[3]); out.append(f"{b[1]:.5f}:{g[0][i]:.1f}>{st['S']:.1f}/{st['ntr']}/{st['chi']:.1f}")
        kn=[]
        for P in PP:
            if P>60: continue
            j=np.argmin(abs(np.log(np.maximum(g[1],1e-3)/P))); jj=max(range(max(0,j-3),min(len(g[1]),j+4)),key=lambda q:g[0][q]); kn.append(f'{P:.3f}->{g[0][jj]:.1f}')
        print(nm,'quarters',len(Q),'sig',round(np.median([x[1] for x in inf]),5),'n',S.n,'nper',S.nper,f'fetch {t1-t0:.1f} clean {t2-t1:.1f} ffa {t3-t2:.1f} s | top',' '.join(out),'| known',' '.join(kn),flush=True)
