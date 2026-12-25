# planets with long years: fit of all dips together. With a known year the star's density limits the path; with an unknown year the length of the dips says how likely each allowed year is.
# usage: from duofit import fit
import sys,os,pickle,json,numpy as np
H='/home/claude/marion/'; EXP=.0204335981; RE=.0091577; G_=2942.2062   # G in Rsun^3/Msun/day^2
# exposures near the dips in which a single pixel jumps by more than 6 sigma: cosmic rays, found in the raw pixels of all dips by the same rule (cosmic.py)
HIT={(211904757,16):(3301.94942,),(212621588,6):(2411.41279,),(212157852,18):(3422.87792,),(211351097,5):(2328.51434,2328.69808)}
LD=[(3300,.40,.33),(3550,.39,.32),(3700,.42,.30),(4000,.60,.13),(4300,.65,.09),(4550,.62,.11),(4850,.54,.17),(5100,.49,.20),(5300,.45,.23),(5500,.41,.26),(5900,.35,.29),(6300,.31,.30)]
def ld(T): a=np.array(LD); return float(np.interp(T,a[:,0],a[:,1])),float(np.interp(T,a[:,0],a[:,2]))
def light(e,dips,src='own',wide=1.3,T14=6.,paths=('sib/vp/','sib/vp_duo/')):
    """dips: list of (campaign, middle in BKJD)"""
    out=[]
    for c,tc in dips:
        if src=='own':
            f=next(H+p+f'{e}_{c}.pkl' for p in paths if os.path.exists(H+p+f'{e}_{c}.pkl')); o=pickle.load(open(f,'rb')); t=o['t']; y=o['z']['all'].astype(float); g=(o['used']['all']|(np.abs(t-tc)<T14/48*1.25+.01))&np.isfinite(y)
        elif src=='bright': o=np.load(H+f'sib/brlc/{e}_{c}.npz'); t,y,g=o['t'],o['z'],(o['u']|(np.abs(o['t']-tc)<T14/48*1.25+.01))&np.isfinite(o['z'])
        else: o=np.load(H+f'sib/evlc/{e}_{c}.npz'); t,y,g=o['t'],o['z'],np.isfinite(o['z'])
        for tq in HIT.get((e,c),()): g=g&(np.abs(t-tq)>.006)      # exposures that a cosmic ray has spoiled
        t,y=t[g],y[g]; m=np.abs(t-tc)<T14/48+wide; x=t[m]-tc; v=y[m]-np.median(y[m]); out0=np.abs(x)>T14/48*1.15
        for _ in range(4): q=np.polyfit(x[out0],v[out0],1); r=v-np.polyval(q,x); s=1.4826*np.median(np.abs(r[out0])); out0=out0&(np.abs(r)<4*s)
        k=out0|(np.abs(x)<=T14/48*1.15); hi=(r>4.5*s)&~out0; k&=~hi; out.append((x[k],v[k],s))
    return out
def model(x,k,b,T,tc,u):
    """x: hours-free days from the reference middle (n points); k,b,T (total length, days), tc: arrays of walkers -> (walkers, n)"""
    sub=(np.arange(7)-3)/7*EXP; X=x[None,:,None]+sub[None,None,:]-tc[:,None,None]; vel=2*np.sqrt(np.maximum((1+k)**2-b**2,1e-6))/T; z=np.sqrt(b[:,None,None]**2+(vel[:,None,None]*X)**2); mu=np.sqrt(np.clip(1-np.minimum(z,1)**2,0,1)); I=(1-u[0]*(1-mu)-u[1]*(1-mu)**2)/(1-u[0]/3-u[1]/6); kk=k[:,None,None]; c=np.clip((1+kk-z)/(2*kk),0,1); return -(kk**2*I*c).mean(2)
def fit(e,dips,R,M,Teff,eR=.03,eM=.03,P=None,cyc=None,src='own',years=None,nw=64,ns=3500,seed=1,T14=6.,verbose=True,depth=None,LL=None,paths=('sib/vp/','sib/vp_duo/'),free=False):
    """free: every dip has its own time (test of the clock). P: known year (then cyc = number of each dip); years: allowed years for the case of two dips"""
    if P is not None and not free: ref=int(np.argmin(np.abs(cyc))); dips=[(c,dips[ref][1]+P*(n-cyc[ref])) for (c,_),n in zip(dips,cyc)]   # the trial times must lie on one clock, or their rounding goes into the year
    D=light(e,dips,src,T14=T14,paths=paths); nd=len(dips); u=ld(Teff); rng=np.random.default_rng(seed); lr=np.log(M/R**3); slr=np.hypot(eM,3*eR); t0=np.array([d[1] for d in dips]); d0=depth or max(1e-5,-np.median(np.concatenate([v[np.abs(x)<T14/48*.6]-np.median(v[np.abs(x)>T14/48*1.2]) for x,v,s in D])))
    def unpack(p):
        k=np.exp(p[:,0]); b=p[:,1]; T=np.exp(p[:,2])
        if P is None or free: tc=p[:,3:3+nd]
        else: tc=p[:,3:4]+p[:,4:5]*np.array(cyc)[None,:]   # corrections of T0 and P
        return k,b,T,tc
    def lnp(p):
        k,b,T,tc=unpack(p); L=np.zeros(len(p)); bad=(b<0)|(b>1+k)|(k<.002)|(k>.3)|(T<.4/24)|(T>1.2)|(np.abs(tc)>.25).any(1); q=np.where(bad)[0]; kk=np.where(bad,.03,k); bb=np.where(bad,.3,b); TT=np.where(bad,.2,T); tt=np.where(bad[:,None],0,tc)
        for i,(x,v,s) in enumerate(D):
            m=model(x,kk,bb,TT,tt[:,i],u); r=v[None,:]-m; A=np.stack([np.ones_like(x),x]); C=np.linalg.inv(A@A.T); w=r@A.T@C; r=r-w@A; L-=.5*(r**2).sum(1)/s**2
        if P is not None: vel=2*np.sqrt(np.maximum((1+kk)**2-bb**2,1e-6))/TT; aR=vel*P/2/np.pi; lro=np.log(3*np.pi/G_/P**2*aR**3*np.pi*4/3/ (4*np.pi/3)); lro=np.log(aR**3*4*np.pi**2/G_/P**2); L-=.5*((lro-lr)/slr)**2
        L[bad]=-np.inf; return L
    p0=np.zeros((nw,3+(nd if P is None or free else 2))); p0[:,0]=np.log(np.sqrt(d0*.92))+.05*rng.normal(size=nw); p0[:,1]=rng.uniform(.05,.75,nw); p0[:,2]=np.log(T14/24)+.05*rng.normal(size=nw); p0[:,3:]=rng.normal(size=(nw,p0.shape[1]-3))*(.01 if P is None or free else np.array([.01,.0005])); lp=lnp(p0); ch=[]
    for it in range(ns):
        for h in (0,1):
            a=np.arange(h,nw,2); o=np.arange(1-h,nw,2); z=((rng.random(len(a))*(np.sqrt(2)-1/np.sqrt(2))+1/np.sqrt(2)))**2; j=rng.choice(o,len(a)); q=p0[j]+z[:,None]*(p0[a]-p0[j]); l=lnp(q); acc=np.log(rng.random(len(a)))<(p0.shape[1]-1)*np.log(z)+l-lp[a]; p0[a[acc]]=q[acc]; lp[a[acc]]=l[acc]
        if it>=ns//3 and it%5==0: ch.append(p0.copy())
    S=np.concatenate(ch); k,b,T,tc=unpack(S); vel=2*np.sqrt((1+k)**2-b**2)/T; pc=lambda v,w=None:[float(q) for q in (np.percentile(v,[50,16,84]) if w is None else wq(v,w))]
    def wq(v,w): i=np.argsort(v); c=np.cumsum(w[i])/w.sum(); return np.interp([.5,.16,.84],c,v[i])
    o=dict(epic=e,src=src,n=[len(x) for x,_,_ in D],noise=[round(s*1e6) for _,_,s in D],k=pc(k),b=pc(b),T14_h=pc(T*24),tc=[[float(t0[i])+v if a==0 else v for a,v in enumerate(pc(tc[:,i]))] for i in range(nd)])
    for i in range(nd): m=o['tc'][i]; q=np.percentile(tc[:,i],[50,16,84]); o['tc'][i]=[float(t0[i]+q[0]),float((q[2]-q[1])/2)]
    if P is not None and free: W=None
    elif P is not None: q=np.percentile(S[:,4],[50,16,84]); o['P']=[P+float(q[0]),float((q[2]-q[1])/2)]; q=np.percentile(S[:,3],[50,16,84]); o['T0']=[float(t0[int(np.argmin(np.abs(cyc)))]+q[0]),float((q[2]-q[1])/2)]; W=None
    else:
        Dl=t0[-1]+np.median(tc[:,-1])-t0[0]-np.median(tc[:,0]); sD=float(np.std(tc[:,-1]-tc[:,0])); o['gap']=[float(Dl),sD]; Y=[]; W=np.zeros(len(S))
        for n in years:
            Pn=Dl/n; aR=vel*Pn/2/np.pi; lro=np.log(aR**3*4*np.pi**2/G_/Pn**2); w=np.exp(-.5*((lro-lr)/slr)**2); ex=(LL or {}).get(n,0.); f=Pn**(-5/3)*np.exp(ex); Y.append((n,Pn,float(w.mean()*f),pc(b,w) if w.sum()>1e-9 else None)); W+=w*f
        tot=sum(y[2] for y in Y); o['years']=[(n,round(Pn,4),round(q/tot,4),None if bb is None else round(bb[0],2)) for n,Pn,q,bb in Y]
    er=rng.normal(1,eR,len(k)); Rp=k*R*er/RE; o['Rp']=pc(Rp,W); o['depth_ppm']=float(np.median(k**2)*1e6); o['b_w']=pc(b,W); aR=vel*(P or 1)/2/np.pi; o['aR']=pc(aR) if P else None; o['loglike']=float(lp.max())
    o['graz']=float(np.average(b>1-k,weights=W)); 
    if verbose: print(json.dumps(o))
    return o,S
