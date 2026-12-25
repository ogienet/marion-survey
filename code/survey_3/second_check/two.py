"""List B: dips seen only two or three times.  Every dip is measured by itself (joint fit with trend and pixel-share or roll terms, length 1 to 8 h, centre free by +-1.2 h) in three curves:
 PLD (pixel shares), roll model, K2SFF.  sigma = strength of the dip divided by the scatter of the same strength at all other good times of the same curve (same length).
usage: two.py no ...   (needs out/cutb.json: clocks of the star to cut out, per line)"""
import os
os.environ['K2LIST']='out/list_b.csv'
import run_sig as rs, pld, pickle, csv
from run_sig import *
HH=(1.0,1.5,2.0,2.5,3.0,3.5,4.2,5.0,6.0,7.0,8.0)
TW=list(csv.DictReader(open(B+'list_two.csv')))
TIMES={int(r['no']):[float(r[k]) for k in ('t1_bkjd','t2_bkjd','t3_bkjd') if r[k]] for r in TW}; DUR={int(r['no']):float(r['dur_h']) for r in TW}; EP={int(r['no']):(int(r['epic']),int(r['campaigns'])) for r in TW}
CB={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+'out/cutb.json')).items()} if os.path.exists(B+'out/cutb.json') else {}
def regood(q,ts,w=.3):
    """the clipping of outliers was blind to the claims and can take away points of a deep dip on a quiet star: inside +-0.3 d of the claimed times a point is left out only if it stands alone (6 sigma from the median of its neighbours)"""
    r=clean(q,[(t,.2) for t in ts]); out=np.min(np.abs(q.t[:,None]-np.array(ts)[None,:]),1)>w; v=r[q.good&out]; sg=1.4826*np.median(np.abs(v-np.median(v))); g=q.good.copy()
    for i in np.where(~out)[0]:
        a=[j for j in (i-2,i-1,i+1,i+2) if 0<=j<len(r) and abs(q.t[j]-q.t[i])<.06]; g[i]=(abs(r[i]-np.median(r[a]))<6*sg) if len(a)>=2 else q.good[i]
    q.nback=int((g&~q.good).sum()); q.good=g; return q
def curves(e,c,ch=None,ts=()):
    ch=ch or CH[str(e)][str(c)]; Q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c]; own=[own_campaign(e,c,ch)]; S=[sff_campaign(e,c,ch)] if os.path.exists(f'{B}data/sff/{e}-c{c:02d}.fits') else []
    if len(ts): [regood(q,ts) for q in Q+own+S]
    return dict(PLD=lambda h,m=None:pld.pset(Q,h/24,m or None)[0],roll=lambda h,m=None:lcset(own,h/24,m or None)[0],K2SFF=(lambda h,m=None:lcset(S,h/24,m or None)[0]) if S else None),Q[0],own[0]
def strength(l,skip=(),pad=.25):
    """z(t) of a curve for one length, calibrated: divided by its clipped scatter at good times away from the skipped times"""
    z=-l.N/np.sqrt(np.maximum(l.D,1e-12))/l.seff; ok=l.D>0.33*l.full; z=np.where(ok,z,np.nan); m=ok.copy()
    for t in skip: m&=np.abs(l.tc-t)>pad+l.dur/2
    v=z[m];
    for _ in range(6): s=np.std(v); v=v[np.abs(v-np.mean(v))<4.0*s]
    return z/np.std(v),float(np.std(v)),ok
def peaks(z,tc,sign,thr,sep,skip=()):
    u=np.where(np.isfinite(z),z*sign,-9).copy(); out=[]
    for t in skip: u[np.abs(tc-t)<sep]=-9
    while True:
        i=int(np.argmax(u))
        if u[i]<thr or len(out)>400: break
        out.append((float(tc[i]),float(u[i]))); u[np.abs(tc-tc[i])<sep]=-9
    return out
def trapz(t,tc,T,f):
    sub=(np.arange(7)-3)/7*EXPO; x=np.abs(t[:,None]+sub-tc); fl=f*T/2; ed=T/2; return np.where(x<=fl,1.,np.where(x>=ed,0.,(ed-x)/max(ed-fl,1e-6))).mean(1)
def tfit(l,X):
    q=l.Q.T@X; d=X@X-q@q; n=-(X@l.r); return (n/d,n/np.sqrt(max(d,1e-15))/l.seff) if d>0.05*(X@X) else (np.nan,0.)
def shape1(l,t0,sz):
    """best trapezoid for one dip: centre, length, flat part; ranges where chi2 rises by 1 (calibrated); against a jump with recovery"""
    best=[]
    for T in np.array([0.7,1,1.4,1.8,2.2,2.6,3,3.5,4,4.6,5.3,6,7,8,9.5])/24:
        for f in (1.,.8,.6,.3,0.):
            for dt in np.arange(-.05,.0501,.0102):
                m=np.abs(l.t-t0-dt)<T/2+.05; X=np.zeros(len(l.t)); X[m]=trapz(l.t[m],t0+dt,T,f); d,z=tfit(l,X); best.append((z/sz,T*24,f,t0+dt,d))
    best=[x for x in best if np.isfinite(x[4])] or [(0.,0.,0.,t0,0.)]; best.sort(reverse=True); b=best[0]; ok=[x for x in best if b[0]**2-x[0]**2<1.0 and x[0]>0] or [b]; v=max([x for x in best if x[2]==0.] or [b]); bx=max([x for x in best if x[2]==1.] or [b]); J=[]
    for tj in np.arange(t0-.2,t0+.2001,.0102):
        for tau in (.08,.25,1.0,9.):
            m=l.t>=tj; X=np.zeros(len(l.t)); X[m]=np.exp(-(l.t[m]-tj)/tau); d,z=tfit(l,X); J.append((z/sz,tj,tau,d)); X=np.zeros(len(l.t)); m=l.t<=tj; X[m]=np.exp((l.t[m]-tj)/tau); d,z=tfit(l,X); J.append((z/sz,tj,-tau,d))
    j=max(J); return dict(z=b[0],T=b[1],f=b[2],tc=b[3],d=b[4],Tlo=min(x[1] for x in ok),Thi=max(x[1] for x in ok),flo=min(x[2] for x in ok),fhi=max(x[2] for x in ok),zbox=bx[0],zvee=v[0],zjump=j[0],jump=j[1:3])
def flat(l,cut):
    """the light with trend and correction taken off, the cut times left out of the fit"""
    m=np.ones(len(l.t),bool)
    for t,w in cut: m&=np.abs(l.t-t)>w
    return m
def clean(q,cuts):
    m=q.good.copy()
    for t,w in cuts: m&=np.abs(q.t-t)>w
    A=q.A[m]; M=A.T@A; M[np.diag_indices_from(M)]+=getattr(q,'pen',0)+1e-9*np.trace(M)/len(M); return q.y-q.A@np.linalg.solve(M,A.T@q.y[m])
def run(no,verbose=True):
    e,c=EP[no]; ts=TIMES[no]; C,Qp,own=curves(e,c,ts=ts); cut=CB.get(no,[]); th=Qp.thr2; R=dict(no=no,epic=e,c=c,times=ts,cut=cut); mids=Qp.t; P=ts[1]-ts[0]
    print(f"#{no} {e} C{c} dips at {' '.join(f'{t:.3f}' for t in ts)} (spacing {P:.3f} d) listed {DUR[no]} h; data {mids[0]:.2f}-{mids[-1]:.2f}; cut out: {', '.join(f'{a[0]:.4f} d' for a in cut) or 'nothing'}")
    LL={}; Z={}
    for nm,f in C.items():
        if f is None: continue
        LL[nm]={h:f(h,cut) for h in HH}; Z[nm]={h:strength(LL[nm][h],ts) for h in HH}
    # one dip at a time, length and centre free in my curve; the other curves are then measured at the same centre and length
    dips=[]
    for t in ts:
        b=(-99,)
        for h in HH:
            l=LL['PLD'][h]; z=Z['PLD'][h][0]; m=np.abs(l.tc-t)<=.0501; u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
            if u[i]>b[0]: b=(float(u[i]),h,float(l.tc[i]),float(-l.N[i]/l.D[i]))
        dips.append(b if b[0]>-90 else (np.nan,DUR[no],t,np.nan))
    hj=[]                                   # common length: largest sum over the dips
    for h in HH:
        s=0
        for t in ts: l=LL['PLD'][h]; z=Z['PLD'][h][0]; m=np.abs(l.tc-t)<=.0501; s+=max(0,np.nanmax(np.where(m,z,-9)) if m.any() else -9)**2
        hj.append((s,h))
    H=max(hj)[1]; R['H']=H; R['dips']=dips; out={}
    for nm in LL:
        l=LL[nm][H]; z,sz,ok=Z[nm][H]; v=[]
        for t,b in zip(ts,dips):
            tc=b[2]; w=.0101 if nm!='PLD' else .0501; ref=tc if nm!='PLD' else t; m=np.abs(l.tc-ref)<=w; u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
            if u[i]<-90: v.append((np.nan,np.nan,np.nan,t)); continue
            i0=int(round((ref-l.tc[0])/l.step)); d=-l.N[i]/l.D[i]; v.append((float(d),float(abs(d/u[i])) if u[i] else np.nan,float(u[i]),float(l.tc[i])))
        out[nm]=v
    R['m']=out; rng=np.random.default_rng(2)
    # joint: the same set of spacings moved over the whole curve
    J={}
    for nm in LL:
        l=LL[nm][H]; z=Z[nm][H][0]; w=l.D/l.seff**2; n=len(l.tc); off=[int(round((t-ts[0])/l.step)) for t in ts]; i0=np.arange(0,n-off[-1]); num=sum(-l.N[i0+o]/l.seff**2 for o in off); den=sum(w[i0+o] for o in off); good=np.all([np.isfinite(z[i0+o]) for o in off],0)
        for t in ts:
            for o in off: good&=np.abs(l.tc[i0+o]-t)>.25
        dd=(num/den)[good]; ee=(num/np.sqrt(den))[good]
        if len(dd)<200: J[nm]=(np.nan,np.nan); continue
        s=1.; v=ee
        for _ in range(6): s=np.std(v); v=v[np.abs(v-v.mean())<4*s]
        x=[a for a in out[nm] if np.isfinite(a[0])]
        if not x: J[nm]=(np.nan,np.nan); continue
        W=[1/a[1]**2 for a in x]; dm=sum(a[0]*b for a,b in zip(x,W))/sum(W); idx=[int(round((a[3]-l.tc[0])/l.step)) for a in x]; nn_=sum(-l.N[i]/l.seff**2 for i in idx); de_=sum(w[i] for i in idx); J[nm]=(float(nn_/de_),float(nn_/np.sqrt(de_)/s))
    R['joint']=J
    # as strong elsewhere, length free
    CNT={}
    for nm in LL:
        zf=np.nanmax(np.array([np.where(np.isfinite(Z[nm][h][0]),Z[nm][h][0],-9) for h in HH]),0); zb=np.nanmax(np.array([np.where(np.isfinite(Z[nm][h][0]),-Z[nm][h][0],-9) for h in HH]),0); tc=LL[nm][HH[0]].tc; own_z=[]
        for t in ts: m=np.abs(tc-t)<=.0501; own_z.append(float(zf[m].max()) if m.any() else np.nan)
        lo=np.nanmin(own_z) if np.isfinite(own_z).any() else 9; dn=peaks(zf,tc,1,min(lo,4.0),.35,ts); up=peaks(zb,tc,1,min(lo,4.0),.35); CNT[nm]=(own_z,[a for a in dn if a[1]>=lo],[a for a in up if a[1]>=lo],dn[:6],up[:5])
    R['cnt']=CNT
    # shape
    R['shape']={}
    for nm in ('PLD','roll','K2SFF'):
        if nm in LL: R['shape'][nm]=[shape1(LL[nm][H],b[2],Z[nm][H][1]) for t,b in zip(ts,dips)]
    # firings, gaps, ends
    R['thr']=[]; tg=Qp.t[Qp.good]
    for t,b,s in zip(ts,dips,R['shape']['PLD']):
        tc=b[2]; T=max(H,s['T'])/24; f=th[np.abs(th-tc)<T/2+.03]; rel=[round(float(x-tc)*24,1) for x in f]; inside=int(np.sum(np.abs(tg-tc)<T/2)); full=T/CAD; g=np.sort(np.r_[tg]); a=g[g<tc-T/2]; b_=g[g>tc+T/2]; gb=np.diff(np.r_[g[(g>tc-T/2-.5)&(g<tc+T/2+.5)]]); before=float(np.sum((g>tc-T/2-.25)&(g<tc-T/2))*CAD/.25); after=float(np.sum((g>tc+T/2)&(g<tc+T/2+.25))*CAD/.25); R['thr'].append(dict(rel=rel,inside=inside/full,maxgap=float(gb.max()*24) if len(gb) else 99,before=before,after=after,start=float(tc-tg[0]),end=float(tg[-1]-tc)))
    # without the points next to firings
    near=lambda q:(np.min(np.abs(q.t[:,None]-th[None,:]),1)<1.6*CAD) if len(th) else np.zeros(len(q.t),bool); R['nothr']={}
    for nm,q in (('PLD',Qp),('roll',own)):
        g=q.good&~near(q)
        if cut: g&=~in_dips(q.t,cut,.03)
        l=pld.mkb(q.t,q.y,q.A,q.pen,g,H/24,'x') if nm=='PLD' else mk(q.t,q.y,q.A,g,H/24,'x'); l.full=l.full; z,sz,ok=strength(LL[nm][H],ts); v=[]
        for x in out[nm]:
            if not np.isfinite(x[0]): v.append((np.nan,np.nan)); continue
            i=int(round((x[3]-l.tc[0])/l.step));
            if l.D[i]<0.25*l.full: v.append((np.nan,np.nan)); continue
            d=-l.N[i]/l.D[i]; v.append((float(d),float(LL[nm][H].seff*sz/np.sqrt(l.D[i]))))
        R['nothr'][nm]=v
    # other places that the spacing would demand or forbid
    R['frac']=[]; l=LL['PLD'][H]; z=Z['PLD'][H][0]; lS=LL.get('K2SFF',{}).get(H); zS=Z['K2SFF'][H][0] if lS is not None else None; dm=J['PLD'][0]
    def meas(t,l=l,z=z):
        i=int(round((t-l.tc[0])/l.step))
        if i<0 or i>=len(l.tc) or not np.isfinite(z[i]): return None
        d=-l.N[i]/l.D[i]; return float(d),float(abs(d/z[i])) if z[i] else np.nan
    t0=dips[0][2]; P1=(dips[-1][2]-dips[0][2])/(len(ts)-1); R['P']=P1; lab=[]
    for k in range(-8,9):
        for m in (1,2,3,4):
            if (m>1 and k%m==0) or (m==4 and k%2==0): continue
            t=t0+k*P1/m
            if m==1 and any(abs(t-b[2])<.05 for b in dips): continue
            if not (mids[0]-.05<t<mids[-1]+.05): continue
            q=meas(t); qs=meas(t,lS,zS) if lS is not None else None; lab.append((m,k,t,q,qs))
    R['frac']=lab
    if verbose: show(R)
    pickle.dump(R,open(f'{B}out/two{no}.pkl','wb')); return R
def show(R):
    p=lambda x:'nan' if not np.isfinite(x) else f'{x*1e6:.0f}'
    print(f"   common length {R['H']} h; free lengths "+' '.join(f"{b[1]}h(z{b[0]:.1f} at {b[2]:.3f})" for b in R['dips']))
    for nm,v in R['m'].items(): print(f"   {nm:5s} "+' | '.join(f"{p(a[0])}+-{p(a[1])} ({a[2]:.1f}s)" for a in v)+f" | joint {p(R['joint'][nm][0])} ({R['joint'][nm][1]:.1f}s) | as strong elsewhere (weakest z {np.nanmin(R['cnt'][nm][0]):.1f}): dips {len(R['cnt'][nm][1])}, brightenings {len(R['cnt'][nm][2])}; strongest other dips "+' '.join(f'{a:.2f}:{b:.1f}' for a,b in R['cnt'][nm][3][:5])+'; brightenings '+' '.join(f'{a:.2f}:{b:.1f}' for a,b in R['cnt'][nm][4][:4]))
    for nm in R['shape']: print(f"   shape {nm:5s} "+' | '.join(f"T {s['T']:.1f} ({s['Tlo']:.1f}-{s['Thi']:.1f}) h flat {s['f']:.1f} ({s['flo']:.1f}-{s['fhi']:.1f}) depth {p(s['d'])} z {s['z']:.1f} box {s['zbox']:.1f} V {s['zvee']:.1f} jump {s['zjump']:.1f}" for s in R['shape'][nm]))
    print('   firings (h from the centre) '+' | '.join(f"{t['rel']} points inside {t['inside']:.2f}, 6 h before {t['before']:.2f}, 6 h after {t['after']:.2f}, longest gap {t['maxgap']:.1f} h, from start {t['start']:.1f} d, to end {t['end']:.1f} d" for t in R['thr']))
    print('   without points next to firings '+' ; '.join(nm+' '+' | '.join(f'{p(a)}+-{p(b)}' for a,b in v) for nm,v in R['nothr'].items()))
    print(f"   other places of the clock {R['P']:.3f} d: "+' '.join(f"[{'P' if m==1 else 'P/'+str(m)} {t:.2f}: "+(f"{p(q[0])}+-{p(q[1])}" if q else 'no data')+(f" S {p(qs[0])}+-{p(qs[1])}" if qs else '')+']' for m,k,t,q,qs in R['frac']),flush=True)
if __name__=='__main__':
    for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
        try: run(no)
        except Exception as ex:
            import traceback; traceback.print_exc()
