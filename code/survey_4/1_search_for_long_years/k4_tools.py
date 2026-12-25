"""Marion Survey, fourth release: tools for the search on the graphics card (K2 stars seen in several campaigns, further planets of a star, Kepler field)
needs k4_gsearch.py (box search on the card), k4_msearch.py (light curves, rounds of search) and k4_nbs.py (statistics) in the same folder"""
import os,sys,glob,time,math,pickle,threading,numpy as np,pandas as pd,concurrent.futures as cf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import k4_msearch as KM,k4_gsearch as KG,k4_nbs as nbs
DK=0.0204335981; SEG=1100; RE=0.0091577
class K2D:
    """the compact K2 light curves of one star list (E = EVEREST, S = K2SFF)"""
    def __init__(s,folder):
        s.f=[]; s.at={}; s.st=pd.read_csv(os.path.join(folder,'stars.csv')).drop_duplicates('epic').set_index('epic')
        for fn in sorted(glob.glob(os.path.join(folder,'k2_c*.npz'))):
            z=np.load(fn); d={k:z[k] for k in z.files}; j=len(s.f); s.f.append(d)
            for i,e in enumerate(d['epic']): s.at.setdefault(int(e),[]).append((int(d['camp']),j,i))
def kdp(d,e,ver='E'):
    """light of one star as pieces of about 22 days: (start, step, number of steps, flux - 1, noise); noise 0 marks a bad step"""
    out=[]
    for c,j,i in sorted(d.at.get(int(e),[])):
        z=d.f[j]; m=len(z['tref']); x=2*np.arange(m)/(m-1.)-1; q=z['tc'][i]; t=z['tref']+q[0]+q[1]*x+q[2]*x*x+q[3]*x**3; code=z['c'+ver][i]; g=code>0
        if g.sum()<300: continue
        sg=np.where(g,z['b'+ver][i]*2.0**((code.astype('f4')-1)/24),0).astype('f4'); r=(z['f'+ver][i].astype('f4')*z['s'+ver][i]).astype('f4'); ns=max(1,int(round(m/SEG))); cut=np.linspace(0,m,ns+1).astype(int)
        for u,v in zip(cut[:-1],cut[1:]):
            k=g[u:v]
            if k.sum()<100: continue
            jj=np.arange(v-u); t0=float(np.median((t[u:v]-jj*DK)[k])); out.append((t0,DK,v-u,r[u:v],sg[u:v]))
    return out
class LK:
    """lets KM.run take the K2 stars"""
    def __init__(s,d,ver): s.d=d; s.ver=ver
    def pieces(s,e): p=kdp(s.d,e,s.ver); return p,[(0,0,1.,0)]*len(p)
def multi(d): return [int(e) for e,v in d.at.items() if len({c if c not in (111,112) else 11 for c,_,_ in v})>=2]   # the two halves of campaign 11 count as one
def lonely(q,be): s1=q['S1']/be; return q['ntr']<3 or s1<4.3 or (s1<6 and ((q['smax']>0.78*q['S'] and q['ntr']<=6) or q['S1']<0.55*q['S']))
def process3(st,find,pmin=.35,pmax=65.,maxround=8,smin=6.6,maxnotch=4,eps=1.,npk=16,gmin=5.5,maxlone=2):
    """search in rounds. a repeating signal is recorded and cut out. a lone deep event is only cut out in a round that finds no repeating signal, and a signal is not called lone if it stays at 6 sigma without its strongest dip:
    the three or four dips of a planet with a long year each look like lone events at wrong trial periods"""
    rec=[]; lone=[]; rot=[]; nper=0; rd=0; nlo=0
    while rd<maxround:
        gS,gP,gT,gW,_,npd=find(st,pmin=pmin,pmax=pmax,eps=eps); nper+=npd; pk=[i for i in nbs.peaks(gS,gP,npk) if gS[i]>=gmin]
        if not pk: break
        med=np.median(gS); sde=(gS[pk[0]]-med)/(1.4826*np.median(np.abs(gS-med))+1e-9); C=[]; ev=[]; got=False; wave=False
        for r,i in enumerate(pk):
            b=st.refine(gP[i],gT[i],gW[i]*KM.DT); q=st.stats(b[1],b[2],b[3])
            if q is None or q['S']<smin: continue
            be=st.beta(b[3]); C.append((q['S']/be,r,b,q,be,lonely(q,be)))
        C.sort(key=lambda x:-x[0])
        for se,r,b,q,be,lo in C:
            if b[1]<3.0 and not got:
                H=nbs.harm_power(st,b[1],b[2]); q['H']=float(H)
                if len(rot)<maxnotch and H>0.95*q['S']**2 and H>45: rot.append((b[1],float(np.sqrt(H)),q['S'])); nbs.notch(st,b[1]); wave=True; break
                if len(rot)>=maxnotch and H>0.7*q['S']**2 and H>45: return rec,lone,nper,rot+[(b[1],float(np.sqrt(H)),q['S'])]
            if lo:
                if all(abs(q['jt']-e[0])>.5*b[3]+KM.DT for e in ev): ev.append((q['jt'],q['smax'],b[3]))
                continue
            if se<smin or got: continue
            q.update(P=b[1],T0=b[2],dur=b[3],beta=be,sde=float(sde),rank=r,rd=rd,nrot=len(rot),Rp=float(np.sqrt(max(q['depth'],0))*st.R/KM.REARTH),nxt=float(gS[pk[1]]) if len(pk)>1 else 0.); rec.append(q); got=True; best=b
        if wave: continue
        rd+=1
        if got: st.mask(best[1],best[2],max(best[3],2*KM.DT)); continue
        nlo+=1
        if not ev or nlo>maxlone: break
        for e in ev: lone.append(e); st.masktime(e[0],1.2*e[2]+KM.DT)
    return rec,lone,nper,rot
def maskp(p,P,T0,w):
    """cut the dips of a known clock out of the pieces"""
    out=[]
    for (a,dt,n,res,sig) in p: t=a+np.arange(n)*dt; ph=(t-T0+P/2)%P-P/2; s=sig.copy(); s[np.abs(ph)<w]=0; out.append((a,dt,n,res,s))
    return out
def best_of(G,st,pmin,pmax,npk=6,eps=1.,mintr=2.6):
    """strongest repeating signal: score, period, time, length (days), number of dips"""
    gS,gP,gT,gW,_,_=G.search(st,pmin=pmin,pmax=pmax,eps=eps,mintr=mintr); best=(0.,0,0,0,0)
    for q in nbs.peaks(gS,gP,npk):
        if gS[q]<5: continue
        b=st.refine(gP[q],gT[q],gW[q]*KM.DT); s=st.stats(b[1],b[2],b[3])
        if s is None or s['ntr']<3 or s['smax']>.78*s['S'] or s['S1']<.55*s['S']: continue
        e=s['S']/st.beta(b[3]); best=max(best,(e,b[1],b[2],b[3],s['ntr']))
    return best
def own_noise(G,p,R,M,n=400,pmin=.35,pmax=400.,seed=5000,nthr=12,mintr=2.6):
    """row 0: the star's light as it is; rows 1 to n: the same light with blocks of 0.8 to 1.6 days shuffled"""
    def one(i): return best_of(G,KM.Star(p,R,M,scramble=(seed+i*37) if i else None),pmin,pmax,mintr=mintr)
    with cf.ThreadPoolExecutor(nthr) as ex: return np.array(list(ex.map(one,range(n+1))))
def fake(P,T0,rp,b,R,M):
    """a planet crossing its star (small planet, quadratic limb darkening, 29.4 min exposures): returns the function that KM.Star adds to the light"""
    a=4.2083*M**(1/3)*P**(2/3)/R; k=rp*RE/R; u1,u2=.45,.25
    def f(t,dt):
        out=np.zeros(len(t),'f4'); ph=(t-T0+P/2)%P-P/2; h=P/np.pi*np.arcsin(min(1.,math.sqrt(max((1+k)**2-b*b,0))/a))/2; m=np.abs(ph)<h+dt; y=np.zeros(m.sum())
        for o in (np.arange(7)-3)/7*dt:
            z=np.sqrt((a*np.sin(2*np.pi*(ph[m]+o)/P))**2+(b*np.cos(2*np.pi*(ph[m]+o)/P))**2); mu=np.sqrt(np.clip(1-np.minimum(z,1)**2,0,1)); I=(1-u1*(1-mu)-u2*(1-mu)**2)/(1-u1/3-u2/6); c=np.clip((1+k-z)/(2*k),0,1); y-=k*k*I*c/7
        out[m]=y; return out
    return f
