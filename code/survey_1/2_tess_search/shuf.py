# Marion Survey: how often does this star's own noise make a signal as strong as the one we saw? blocks of about a day are shuffled inside each sector, then searched exactly like the real data
import os,sys,time,threading,pickle,math,numpy as np,pandas as pd
import concurrent.futures as cf
D=os.path.dirname(os.path.abspath(__file__))+os.sep; SV=r'DATA_FOLDER'; sys.path.insert(0,D)
import nbs, msearch as M, gsearch as G
def best(st,find,npk=8):
    """strongest signal that passes the survey's own cuts (first round only)"""
    gS,gP,gT,gW,_,_=find(st,pmin=.35,pmax=65.,eps=1.); b0=(0.,0.,0)
    for i in nbs.peaks(gS,gP,npk):
        if gS[i]<5.5: break
        b=st.refine(gP[i],gT[i],gW[i]*M.DT); q=st.stats(b[1],b[2],b[3])
        if q is None: continue
        s=q['S']/st.beta(b[3]); a=4.2083*st.M**(1/3)*b[1]**(2/3); rp=math.sqrt(max(q['depth'],0))*st.R/.0091577; tm=24*b[1]/math.pi*math.asin(min(1,(st.R+rp*.0091577)/a))
        ok=(q['S1']/q['S']*s>=.75*7)&(q['ntr']>=3)&(q['chi']<2.2)&(q['S2']<max(3.8,.35*q['S']))&(q['npos']/max(q['nsec'],1)>=.6)&(b[3]*24<1.5*tm+.17)&(rp<4)
        if ok and s>b0[0]: b0=(s,b[1],q['ntr'])
    return b0
def run(jobs,n,out,nthr=12,limit=None):
    """jobs: list of (name,lib,tid,R,M)"""
    gp=G.Gpu(); lk=threading.Lock(); done=pickle.load(open(out,'rb')) if os.path.exists(out) else {}
    def find(st,**k):
        with lk: return gp.search(st,**k)
    for nm,lib,t,R,Ms in jobs:
        have=done.get(nm,[]); t0=time.time(); p,sc=lib.pieces(t)
        def one(k):
            st=M.Star(p,R,Ms,scramble=100003*(k+1)); return best(st,find)
        with cf.ThreadPoolExecutor(nthr) as ex: x=list(ex.map(one,range(len(have),n)))
        done[nm]=have+x; pickle.dump(done,open(out,'wb')); s=np.array([a[0] for a in done[nm]]); print(nm,len(p),'sectors',len(s),'shuffles',f'{time.time()-t0:.0f} s; strongest {np.sort(s)[::-1][:5].round(1)}, 90% below {np.percentile(s,90):.2f}',flush=True)
def fap(s,S0):
    """share of shuffles at or above S0; for rarer cases an exponential tail through the top tenth"""
    s=np.sort(np.asarray(s,float))[::-1]; n=len(s); k=max(8,n//10); u=s[k]; m=(s[:k]-u).mean(); emp=(s>=S0).mean(); return emp,(k/n)*math.exp(-max(S0-u,0)/max(m,1e-3))
