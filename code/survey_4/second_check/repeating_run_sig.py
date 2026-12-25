from analyse import *
CH=json.load(open(B+'out/choice.json'))
FAST={246645815,210814335,204210698,205072354}
DN={int(e):(12.0 if g.dur_h.min()<=1.0 else 6.0) for e,g in LIST.groupby('epic')}
def f0(x): return 'nan' if x is None or not np.isfinite(x) else f'{x*1e6:.0f}'
class Camp: pass
def own_campaign(e,c,ch,r=None,dt=None,win=None,deg=None,o=None):
    if o is None: o=load_tpf(e,c); roll_pos(o)
    q=Camp(); q.o=o; q.c=c; g=o.g0; q.g=g; q.t=o.t[g]; q.s=o.s[g]; q.b=o.b[g]
    q.ap=aperture(o,*ch['cen'],r or ch['r']); y=np.nansum(o.g[g]*q.ap,axis=(1,2)); q.med=np.median(y); q.y=y/q.med-1
    q.A=design(q.t,dt or ch['dt'],q.s,q.b,win or ch['win'],deg or ch['deg'],ch['prots'])
    q.T=np.hstack([spline_basis(q.t,dt or ch['dt'])]+harm(q.t,ch['prots']))
    q.good,q.sg,q.res=robust_fit(q.y,q.A,dn=DN.get(int(e),4.5))
    q.thr=np.sort(o.t[o.thr&np.isfinite(o.t)]); return q
def mk(t,y,A,g,dur,name,step=0.005):
    o=LC(); o.name=name; o.dur=dur; o.good=g
    o.t=t[g]; o.y=y[g]; o.Q=orth(A[g]); o.r=o.y-o.Q@(o.Q.T@o.y); o.step=step
    o.tc,o.N,o.D,o.full=ses(o.t,o.r,o.Q,dur,step)
    ok=o.D>0.5*o.full; z=(o.N/np.sqrt(np.maximum(o.D,1e-12)))[ok]; o.seff=1.4826*np.median(np.abs(z-np.median(z))); o.srms=np.std(z)
    return o
def sff_campaign(e,c,ch,ext=1):
    t,y,arc,raw=sff(e,c,ext); q=Camp(); q.c=c; q.t=t; q.med=np.median(y); q.y=y/q.med-1; best=None
    for dt in ((0.15,0.2,0.3) if int(e) in FAST else (0.5,0.75,1.0,1.5)):
        A=np.hstack([spline_basis(t,dt)]+harm(t,ch['prots'])); g,sg,r=robust_fit(q.y,A,dn=DN.get(int(e),4.5))
        L=mk(q.t,q.y,A,g,1.2/24,'x'); m=(L.D>0.6*L.full); d=-(L.N/np.maximum(L.D,1e-9))[m]; sc=1.4826*np.median(np.abs(d-np.median(d)))
        if best is None or sc<best[0]: best=(sc,A,g,sg,dt)
    q.A,q.good,q.sg,q.dt=best[1:]; return q
def lcset(qs,dur,mask=None,pad=0.03):
    L=[]
    for q in qs:
        g=q.good.copy()
        if mask: g&=~in_dips(q.t,mask,pad)
        L.append(mk(q.t,q.y,q.A,g,dur,f'c{q.c}'))
    return L
def stats(lcs,P,T0,dur,rand=1500):
    N=nullscan(lcs,P,T0,dur); s={}
    k0=np.isfinite(N['d0']); d0=N['d0'][k0]; kk=N['zr']>-50; dr=N['dr'][kk]; zr=N['zr'][kk]
    s['depth0'],s['ferr0'],s['ndips']=N['claim']; s['depth'],s['ferr'],s['off']=N['claimr']
    s['err']=float(np.std(d0)); s['errmad']=float(1.4826*np.median(np.abs(d0-np.median(d0)))); s['mean0']=float(np.mean(d0))
    s['sig0']=s['depth0']/s['err']; s['sig']=s['depth']/s['err']
    s['zr']=s['depth']/s['ferr']; s['n_other']=len(zr); s['deepest_other']=float(dr.max()); s['zmax_other']=float(zr.max()); s['rank']=int((zr>=s['zr']).sum()); s['rankd']=int((dr>=s['depth']).sum())
    s['deepest_other_ph']=float(N['ph'][kk][np.argmax(dr)])
    if rand:
        a,b=randclocks(lcs,P,T0,dur,rand); s['rand_n']=rand; s['rand_ge']=int((a>=s['zr']).sum()); s['rand_zmax']=float(a.max()); s['rand_z99']=float(np.percentile(a,99)); s['rand_std']=float(np.std(b)); s['rand_ge4']=float((b/np.std(b)>=4).mean()); s['rand_ge3']=float((b/np.std(b)>=3).mean())
        s['zcal']=s['depth0']/s['ferr0']/s['rand_std']; s['zcalr']=s['zr']/s['rand_std']
    s['N']=N; return s
def dips(lcs,P,T0,infl):
    d,e,ev=clock(lcs,P,T0); return [(a,k,t,x,s*infl,f) for a,k,t,x,s,f in ev]
def wmean(x,s):
    if len(x)==0: return np.nan,np.nan
    w=1/np.array(s)**2; return float((np.array(x)*w).sum()/w.sum()),float(1/np.sqrt(w.sum()))
def pixel_loss(q,L,P,T0,dur,shifts):
    o=q.o; idx=np.where(q.g)[0][L.good]; cube=o.g[idx]; ny,nx=cube.shape[1:]; Y=cube.reshape(len(idx),-1); Y=np.where(np.isfinite(Y),Y,0)
    R=Y-L.Q@(L.Q.T@Y)
    def loss(T):
        k,tk=events(P,T,L.tc[0],L.tc[-1]); S=np.zeros(len(L.t))
        for a in tk: S+=tmpl(L.t,a,dur)
        qS=L.Q.T@S; D=(S*S).sum()-(qS*qS).sum(); return -(S@R)/max(D,1e-9),D
    I,D=loss(T0); nul=np.array([loss(T0+x)[0] for x in shifts])
    return I.reshape(ny,nx),nul.reshape(len(shifts),ny,nx),D

def grp(ev):
    x=np.array([a[3] for a in ev]); s=np.array([a[4] for a in ev]); k=np.array([a[1] for a in ev]); c=np.array([a[0] for a in ev]); g={}
    o1=wmean(x[k%2==1],s[k%2==1]); e1=wmean(x[k%2==0],s[k%2==0]); g['odd']=o1; g['even']=e1; g['oe']=abs(o1[0]-e1[0])/np.hypot(o1[1],e1[1]) if len(x)>1 else np.nan
    g['camp']={a:(*wmean(x[c==a],s[c==a]),int((c==a).sum())) for a in dict.fromkeys(c)}
    m=wmean(x,s); g['chi2']=float((((x-m[0])/s)**2).sum()); g['n']=len(x); g['wo']=(np.nan,np.nan); g['maxshare']=np.nan
    if len(x)>1:
        j=np.argmax(x/s**2); kk=np.arange(len(x))!=j; g['wo']=wmean(x[kk],s[kk]); g['maxshare']=float((x/s**2)[j]/(x/s**2).sum())
    g['npos']=int((x>0).sum()); return g
def exact(lcs,P,T0,dur):
    """all dips fitted at once (also what trend and roll terms take away jointly)"""
    n=0.;d=0.;out={}
    for o in lcs:
        k,tk=events(P,T0,o.tc[0],o.tc[-1]); S=np.zeros(len(o.t))
        for a in tk:
            i0,i1=np.searchsorted(o.t,[a-dur/2-EXPO,a+dur/2+EXPO])
            if i1>i0: S[i0:i1]+=tmpl(o.t[i0:i1],a,dur)
        qS=o.Q.T@S; D=S@S-qS@qS; N=S@o.r; n+=N/o.seff**2; d+=D/o.seff**2; out[o.name]=(-N/D if D>0 else np.nan, o.seff/np.sqrt(D) if D>0 else np.nan)
    return (-n/d,1/np.sqrt(d),out) if d>0 else (np.nan,np.nan,out)

def analyse_star(e,rand=1500):
    e=int(e); rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); sigs=[(r.period_d,r.t0_bkjd,r.dur_h/24) for r in rows]; ch=CH[str(e)]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    out=[]
    for i,r in enumerate(rows):
        P,T0,dur=sigs[i]; oth=others(sigs,i)
        L=lcset(own,dur); F=lcset(S,dur); so=stats(L,P,T0,dur,rand); sf=stats(F,P,T0,dur,rand)
        res=dict(no=int(r.no),epic=e,P=P,T0=T0,dur=dur,camps=str(r.campaigns),own=so,sff=sf)
        if oth:
            res['own_m']=som=stats(lcset(own,dur,oth),P,T0,dur,0); res['sff_m']=sfm=stats(lcset(S,dur,oth),P,T0,dur,0)
        Tb=T0+so['off']; infl=so['rand_std']; infs=sf['rand_std']; res['Tb']=Tb
        ev=dips(L,P,Tb,infl); evf=dips(F,P,Tb,infs); res['ev']=ev; res['evf']=evf; res['g']=grp(ev); res['gf']=grp(evf)
        h=clock_fast(L,P,Tb+P/2); hf=clock_fast(F,P,Tb+P/2); res['half']=(float(h[0][0]),so['err'],float(hf[0][0]),sf['err'])
        tp=[];near=[]
        for a,k,t,x,s,f in ev:
            q=[q for q in own if f'c{q.c}'==a][0]; j=np.searchsorted(q.thr,t)
            if j>0 and j<len(q.thr): tp.append((t-q.thr[j-1])/max(q.thr[j]-q.thr[j-1],1e-3)); near.append(min(t-q.thr[j-1],q.thr[j]-t)<dur/2+CAD)
            else: tp.append(np.nan); near.append(False)
        tp=np.array(tp); near=np.array(near); x=np.array([a[3] for a in ev]); s=np.array([a[4] for a in ev]); z=np.exp(2j*np.pi*tp[np.isfinite(tp)])
        res['thr']=dict(R=float(np.abs(z.mean())) if len(z) else np.nan,n=len(z),near=int(near.sum()),dnear=wmean(x[near],s[near]),dfar=wmean(x[~near],s[~near]),pthr=P/THRP,tp=tp.tolist())
        raw=[mk(q.t,q.y,q.T,q.good,dur,f'c{q.c}') for q in own]; d=clock_fast(raw,P,Tb); nn=nullscan(raw,P,T0,dur); res['raw']=(float(d[0][0]),float(np.nanstd(nn['d0'])))
        res['pix']=[]
        for q,l in zip(own,L):
            ex=max(dur,1.5/24)+0.04; sh=np.linspace(ex,P-ex,60); I,NU,D=pixel_loss(q,l,P,Tb,dur,sh); res['pix'].append(dict(c=q.c,I=I,NU=NU,D=D,img=q.o.img,ap=q.ap,val=q.o.val))
        out.append(res)
        print(f"#{r.no} {e} C{r.campaigns} P={P} dur={r.dur_h}h | OWN n={so['ndips']} d0={f0(so['depth0'])} ref={f0(so['depth'])} (off {so['off']:+.3f}) err={f0(so['err'])}/{f0(so['errmad'])} sig0={so['sig0']:.1f} sig={so['sig']:.1f} other_max={f0(so['deepest_other'])} rank={so['rankd']}/{so['n_other']} rand>= {so['rand_ge']}/{so['rand_n']} zcal={so['zcal']:.1f}")
        print(f"     SFF n={sf['ndips']} d0={f0(sf['depth0'])} ref={f0(sf['depth'])} (off {sf['off']:+.3f}) err={f0(sf['err'])}/{f0(sf['errmad'])} sig0={sf['sig0']:.1f} sig={sf['sig']:.1f} other_max={f0(sf['deepest_other'])} rank={sf['rankd']}/{sf['n_other']} rand>= {sf['rand_ge']}/{sf['rand_n']} zcal={sf['zcal']:.1f}")
        if oth: print(f"     others masked: OWN n={som['ndips']} d={f0(som['depth'])} sig={som['sig']:.1f} other={f0(som['deepest_other'])} | SFF d={f0(sfm['depth'])} sig={sfm['sig']:.1f} other={f0(sfm['deepest_other'])}")
        g=res['g']; gf=res['gf']
        print(f"     camp own "+' '.join(f"{k}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for k,v in g['camp'].items())+' | sff '+' '.join(f"{k}:{f0(v[0])}+-{f0(v[1])}(n{v[2]})" for k,v in gf['camp'].items()))
        print(f"     odd {f0(g['odd'][0])}+-{f0(g['odd'][1])} even {f0(g['even'][0])}+-{f0(g['even'][1])} oe={g['oe']:.1f} (sff {gf['oe']:.1f}) chi2={g['chi2']:.1f}/{g['n']-1} pos {g['npos']}/{g['n']} w/o deepest {f0(g['wo'][0])}+-{f0(g['wo'][1])} share {g['maxshare']:.2f} | half-P own {f0(res['half'][0])} sff {f0(res['half'][2])}")
        th=res['thr']; print(f"     thr: P/thr={th['pthr']:.3f} R={th['R']:.2f} n={th['n']} near={th['near']} dnear {f0(th['dnear'][0])}+-{f0(th['dnear'][1])} dfar {f0(th['dfar'][0])}+-{f0(th['dfar'][1])} | no roll corr: {f0(res['raw'][0])}+-{f0(res['raw'][1])}",flush=True)
    return dict(e=e,own=own,sff=S,res=out)
