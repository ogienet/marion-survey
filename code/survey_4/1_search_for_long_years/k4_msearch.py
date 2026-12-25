# Marion Survey: load the light curves of many sectors, search every star over all years at once
import numpy as np, os, glob, time, pickle, threading, math, concurrent.futures as cf
import k4_nbs as nbs
DT=nbs.DT; REARTH=nbs.REARTH; SIG=np.concatenate([[0.],5e-5*10**(np.arange(255)/40.)]).astype('f4')   # noise code -> noise
class Lib:
    """all sector files of several folders; if a star has the same sector twice, the first folder wins"""
    def __init__(s,folders,secs=None,quiet=False):
        s.sec=[]; idx=[]; t0=time.time(); J=[]
        for a,d in enumerate(folders):
            for p in sorted(glob.glob(os.path.join(d,'s[0-9][0-9][0-9].npz'))):
                k=int(os.path.basename(p)[1:4])
                if secs is None or k in secs: J.append((a,k,p))
        def rd(j):
            z=np.load(j[2]); f=z.files
            if 'q' in f: q=z['q']
            else: b=np.empty((len(z['lo']),2),'u1'); b[:,0]=z['lo']; b[:,1]=z['hi']; q=b.view('<i2')[:,0]
            return dict(q=q,code=z['code'],**{k:z[k] for k in ('tid','t0','dt','n','off','cc','crowd','step')})
        with cf.ThreadPoolExecutor(12) as ex: R=list(ex.map(rd,J))
        for i,((a,k,p),z) in enumerate(zip(J,R)): s.sec.append((k,z)); m=len(z['tid']); idx.append(np.stack([z['tid'].astype('i8'),np.full(m,k),np.full(m,a),np.full(m,i),np.arange(m)],1))
        x=np.concatenate(idx); x=x[np.lexsort((x[:,2],x[:,1],x[:,0]))]; keep=np.r_[True,(np.diff(x[:,0])!=0)|(np.diff(x[:,1])!=0)]; s.idx=x[keep]; s.tid,s.first=np.unique(s.idx[:,0],return_index=True); s.last=np.append(s.first[1:],len(s.idx))
        if not quiet: print(f'{len(s.idx)} light curves of {len(s.tid)} stars from {len(J)} files, {sum(z["q"].nbytes+z["code"].nbytes for _,z in s.sec)/1e9:.1f} GB, {time.time()-t0:.0f} s',flush=True)
    def pieces(s,tid):
        i=np.searchsorted(s.tid,tid)
        if i>=len(s.tid) or s.tid[i]!=tid: return [],[]
        out=[];sc=[]
        for _,k,a,f,r in s.idx[s.first[i]:s.last[i]]:
            z=s.sec[f][1]; u,v=int(z['off'][r]),int(z['off'][r+1]); out.append((float(z['t0'][r]),float(z['dt'][r]),int(z['n'][r]),z['q'][u:v].astype('f4')*z['step'][r],SIG[z['code'][u:v]])); sc.append((int(k),int(z['cc'][r]),float(z['crowd'][r]),int(a)))
        # a light curve whose noise is impossibly low for this star, or that is almost all another star's light, is left out
        v=np.array([np.median(q[4][q[4]>0])*math.sqrt(q[1]/DT) if (q[4]>0).any() else np.nan for q in out]); md=np.nanmedian(v) if np.isfinite(v).any() else 1.; ok=[not((sc[i][3]>0 and sc[i][2]<.03) or (len(out)>=3 and v[i]<.5*md)) for i in range(len(out))]
        return [x for x,k in zip(out,ok) if k],[x for x,k in zip(sc,ok) if k]
T87=862.0   # start of sector 87 in the same clock (BTJD), used to compare depths before and after
class Star(nbs.Star):
    def stats(s,P,T0,dur):
        q=super().stats(P,T0,dur)
        if q is None: return None
        c,N,D,ch=nbs.events(*s.a(),DT,P,T0,dur); new=(T0+c*P)>T87
        for nm,m in (('old',~new),('new',new)):
            x=D[m].sum(); q['d'+nm]=float(-N[m].sum()/x) if x>0 else np.nan; q['e'+nm]=float(1/np.sqrt(x)) if x>0 else np.nan; q['n'+nm]=int((D[m]>0).sum())
        return q
def process(st,find,pmin=.35,pmax=65.,maxround=4,smin=6.6,maxnotch=5,eps=1.,npk=16,gmin=5.5):
    """rounds of search. every strong trial of the coarse grid is refined first, then judged. a round ends with: a wave from the star itself (removed), a periodic dip (recorded, masked), or lone deep events (listed, masked)"""
    rec=[]; lone=[]; rot=[]; nper=0; rd=0
    while rd<maxround:
        gS,gP,gT,gW,_,npd=find(st,pmin=pmin,pmax=pmax,eps=eps); nper+=npd; pk=[i for i in nbs.peaks(gS,gP,npk) if gS[i]>=gmin]
        if not pk: break
        med=np.median(gS); sde=(gS[pk[0]]-med)/(1.4826*np.median(np.abs(gS-med))+1e-9); C=[]; ev=[]; got=False; wave=False
        for r,i in enumerate(pk):
            b=st.refine(gP[i],gT[i],gW[i]*DT); q=st.stats(b[1],b[2],b[3])
            if q is None or q['S']<smin: continue
            be=st.beta(b[3]); lonely=(q['smax']>0.78*q['S'] and q['ntr']<=6) or q['S1']<0.55*q['S'] or q['ntr']<3; C.append((q['S']/be,r,b,q,be,lonely))
        C.sort(key=lambda x:-x[0])
        for se,r,b,q,be,lonely in C:
            if b[1]<3.0 and not got:   # a wave is only looked for while no planet has been recorded in this round (otherwise the planet's own harmonics look like one)
                H=nbs.harm_power(st,b[1],b[2]); q['H']=float(H)
                if len(rot)<maxnotch and H>0.95*q['S']**2 and H>45: rot.append((b[1],float(np.sqrt(H)),q['S'])); nbs.notch(st,b[1]); wave=True; break
                if len(rot)>=maxnotch and H>0.7*q['S']**2 and H>45: return rec,lone,nper,rot+[(b[1],float(np.sqrt(H)),q['S'])]
            if lonely:                      # one event carries it
                if all(abs(q['jt']-e[0])>.5*b[3]+DT for e in ev): ev.append((q['jt'],q['smax'],b[3]))
                continue
            if se<smin or got: continue
            q.update(P=b[1],T0=b[2],dur=b[3],beta=be,sde=float(sde),rank=r,rd=rd,nrot=len(rot),Rp=float(np.sqrt(max(q['depth'],0))*st.R/REARTH),nxt=float(gS[pk[1]]) if len(pk)>1 else 0.); rec.append(q); got=True; best=b
        if wave: continue
        rd+=1
        if got: st.mask(best[1],best[2],max(best[3],2*DT))
        if not got and not ev: break
        for e in ev: lone.append(e); st.masktime(e[0],1.2*e[2]+DT)
    return rec,lone,nper,rot
def loadp(out):
    R=[]
    if not os.path.exists(out): return R
    with open(out,'rb') as f:
        while True:
            try: R.append(pickle.load(f))
            except EOFError: break
            except Exception: break
    return R
def run(lib,stars,out,find,nthr=12,inj=None,scramble=None,sign=1.,limit_s=None,log=print,every=2000,**kw):
    """stars: list of (tid,R,M). results are added to a file as they come, so a stop loses little"""
    done=set()
    if os.path.exists(out):
        last=0
        with open(out,'rb') as f:
            while True:
                try: done.add(pickle.load(f)['tid']); last=f.tell()
                except EOFError: break
                except Exception: break
        if last<os.path.getsize(out):
            with open(out,'r+b') as f: f.truncate(last)
    todo=[x for x in stars if x[0] not in done]; lock=threading.Lock(); f=open(out,'ab'); t0=time.time(); cnt=[0,0,0]; stop=[False]
    def one(x):
        if stop[0]: return
        tid,R,M=x; r=dict(tid=int(tid))
        try:
            p,sc=lib.pieces(tid); st=Star(p,R,M,sign=sign,inject=(inj[tid] if inj else None),scramble=scramble) if p else None
            if st is None or not st.nch or st.ngood<800: r.update(n=0)
            else:
                rec,lone,npd,rot=process(st,find,**kw); r.update(rot=rot,n=st.nch,ngood=st.ngood,wtyp=st.wtyp,Tb=st.Tb,rec=rec,lone=lone,npd=npd,secs=[a[0] for a in sc],src=[a[3] for a in sc])
        except Exception as e: r.update(err=repr(e)[:200])
        with lock:
            pickle.dump(r,f); cnt[0]+=1; cnt[1]+=len(r.get('rec',[])); cnt[2]+='err' in r
            if cnt[0]%50==0: f.flush()
            if cnt[0]%every==0: log(f'{cnt[0]}/{len(todo)} stars, {cnt[1]} signals, {cnt[2]} errors, {time.time()-t0:.0f} s',flush=True)
        if limit_s and time.time()-t0>limit_s: stop[0]=True
    with cf.ThreadPoolExecutor(nthr) as ex: list(ex.map(one,todo,chunksize=1))
    f.close(); log(f'finished {cnt[0]} of {len(todo)} in {time.time()-t0:.0f} s, {cnt[1]} signals, {cnt[2]} errors',flush=True); return cnt[0]==len(todo)
