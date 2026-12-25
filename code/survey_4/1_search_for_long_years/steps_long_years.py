"""The steps around the search programs, as they were run in a notebook: the search itself, the limits, the pairs of single dips, the search of our own stars against their own noise, and the test of bad moments."""
import os,pickle,numpy as np,pandas as pd,concurrent.futures as cf; import k4_tools as T,k4_duo as DU; KM=T.KM; KM.process=T.process3; G=T.KG.Gpu(); kdp=T.kdp
B=os.path.abspath('.cache/marion/kep2')+os.sep; KD={k:T.K2D(f) for k,f in DU.fold.items()}; ML={k:T.multi(d) for k,d in KD.items()}
find2=lambda st,**kw: G.search(st,mintr=2.0,**kw)
def search(tag,**kw):
    """all campaigns of a star at once, years of 0.5 to 450 days; kw: sign=-1. for light turned upside down, scramble=11 for shuffled light"""
    for k,d in KD.items(): KM.run(T.LK(d,'E'),[(e,float(d.st.R[e]),float(d.st.M[e])) for e in ML[k] if e in d.st.index],B+f'out/{tag}_{k}.pkl',find2,nthr=12,pmin=.5,pmax=450.,maxround=8,every=5000,**kw)
def in_k2sff(lst,e,R,M,P,T0,dur):
    """strength of the same clock in the K2SFF light"""
    p=kdp(KD[lst],e,'S'); q=KM.Star(p,R,M,dmax_re=6.).stats(P,T0,dur) if p else None; return (q['S'],q['ntr']) if q else (np.nan,np.nan)
# eS: score after the star's red noise; eS1: without the strongest dip; ntr: dips; chi: spread of the depths; fd: length of the dips against that of a planet crossing the middle of the star
limits=lambda t: t[(t.eS>=8.)&(t.eS1>=4.3)&(t.ntr>=3)&(t.chi<4)&(t.fd.between(.15,1.8))&(t.Rp<6)&(t.P>25)&(t.S_sff>=3.3)]
def pairs(D,smin=6.5,s2min=3.5,clocks=lambda e:[]):
    """D: list from k4_duo.py; clocks(e): repeating signals of the star with a score of 7 or more, as (P, T0, length, score, dips)"""
    out=[]
    for (k,e,L,W,ne,ns) in D:
        ck=clocks(e); onclock=lambda t,h: next((round(c[0],3) for c in ck if abs((t-c[1]+c[0]/2)%c[0]-c[0]/2)<.5*c[2]+h/48+.03 and not (c[0]>25 and c[4]<=3)),None)
        for a in L:
            for b in L:
                if a[1]>=b[1] or a[0]==b[0] or min(a[2],b[2])<smin or min(a[5],b[5])<s2min or not .6<a[4]/b[4]<1.67 or not .45<a[3]/b[3]<2.2: continue
                d=KD[k]; out.append(dict(lst=k,epic=e,t1=a[1],t2=b[1],S1=a[2],S2=b[2],h1=a[3],h2=b[3],d1=a[4]*1e6,d2=b[4]*1e6,sf1=a[5],sf2=b[5],ck1=onclock(a[1],a[3]),ck2=onclock(b[1],b[3]),Rp=float(d.st.R[e])*109.076*np.sqrt(max((a[4]+b[4])/2,0))))
    t=pd.DataFrame(out); return t[(t.Rp<14)&t.ck1.isna()&t.ck2.isna()] if len(t) else t
def own_stars(p,R,M,planets,n=300):
    """a star of our lists: cut out the dips of its known planets (P, T0, length in days), then compare the strongest signal with those of n shuffled copies of the same light"""
    for P,T0,w in planets: p=T.maskp(p,P,T0,.62*w+.02)
    h=T.own_noise(G,p,R,M,n=n,nthr=12); return h[0],float((h[1:,0]>=h[0,0]).mean())
def light_near(d,e,ver,lo,hi):
    q=[(a+dt*np.arange(n),f,s) for a,dt,n,f,s in kdp(d,e,ver) if a<hi and a+dt*n>lo]
    if not q: return (np.array([]),)*3
    t,f,s=(np.concatenate([x[i] for x in q]) for i in range(3)); g=(t>lo)&(t<hi)&(s>0)&np.isfinite(f); return t[g],f[g],s[g]
def dim_at(ver,tc,windows,off,wide=.45):
    """how dim is every star in the given windows (hours from tc)? off(x): True for the hours that give the normal light. returns sigma for each star and window"""
    out=[]
    for k,d in KD.items():
        for e in d.at:
            t,y,s=light_near(d,e,ver,tc-wide,tc+wide)
            if len(t)<20: continue
            x=(t-tc)*24; b=off(x)
            if (b&(x<0)).sum()<8 or (b&(x>0)).sum()<8: continue
            p=np.polyfit(x[b],y[b],1); r=y-np.polyval(p,x); n=max(1.4826*np.median(np.abs(r[b]-np.median(r[b]))),np.median(s)); out.append((k,e)+tuple(-r[(x>u)&(x<v)].mean()/(n/np.sqrt(((x>u)&(x<v)).sum())) if ((x>u)&(x<v)).sum()>=2 else np.nan for u,v in windows))
    return pd.DataFrame(out)
# third dip of Marion-4 c: dim_at('E',3453.2949,((-1.55,-.05),(.4,1.9)),lambda x:(x<-2.2)|(x>2.6)) and the same with 'S'
