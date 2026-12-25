"""List B: dips seen only two or three times.  Every dip is measured by itself (joint fit with trend and pixel-share or roll terms, length 1 to 8 h, centre free by +-1.2 h) in three curves:
 PLD (pixel shares), roll model, K2SFF.  sigma = strength of the dip divided by the scatter of the same strength at all other good times of the same curve (same length).
usage: two.py no ...   (needs out/cutb.json: clocks of the star to cut out, per line)"""
import os
os.environ['K2LIST']='out/list_d.csv'
import run_sig as rs, pld, pickle, csv
from run_sig import *
HH=(1.0,1.5,2.0,2.5,3.0,3.5,4.2,5.0,6.0,7.0,8.0)
TW=list(csv.DictReader(open(B+'list_d.csv')))
TIMES={int(r['no']):[float(r[k]) for k in ('t1_bkjd','t2_bkjd','t3_bkjd') if r[k]] for r in TW}; DUR={int(r['no']):float(r['dur_h']) for r in TW}; EP={int(r['no']):(int(r['epic']),[(111 if float(r[k])<2848.5 else 112) if r['campaigns']=='11' else int(r['campaigns']) for k in ('t1_bkjd','t2_bkjd')]) for r in TW}
CB={int(k):[tuple(a) for a in v] for k,v in json.load(open(B+'out/cutb.json')).items()} if os.path.exists(B+'out/cutb.json') else {}
def regood(q,ts,w=.3):
    """the clipping of outliers was blind to the claims and can take away points of a deep dip on a quiet star: inside +-0.3 d of the claimed times a point is left out only if it stands alone (6 sigma from the median of its neighbours)"""
    r=clean(q,[(t,.2) for t in ts]); out=np.min(np.abs(q.t[:,None]-np.array(ts)[None,:]),1)>w; v=r[q.good&out]; sg=1.4826*np.median(np.abs(v-np.median(v))); g=q.good.copy()
    for i in np.where(~out)[0]:
        a=[j for j in (i-2,i-1,i+1,i+2) if 0<=j<len(r) and abs(q.t[j]-q.t[i])<.06]; g[i]=(abs(r[i]-np.median(r[a]))<6*sg) if len(a)>=2 else q.good[i]
    q.nback=int((g&~q.good).sum()); q.good=g; return q
def eve_campaign(e,c,ch,col='FLUX'):
    d=fits.open(f'{B}data/eve/{e}-c{c:02d}.fits')[1].data; t=np.array(d['TIME'],float); y=np.array(d[col],float); q0=np.array(d['QUALITY'],int); bad=(BAD&~16384) if c==112 else BAD
    k=np.isfinite(t)&np.isfinite(y)&((q0&(bad&((1<<21)-1)))==0); t=t[k]; y=y[k]; q=Camp(); q.c=c; q.t=t; q.med=np.median(y); q.y=y/q.med-1; best=None
    for dt in (0.5,0.75,1.0,1.5):
        A=np.hstack([spline_basis(t,dt)]+harm(t,ch['prots'])); g,sg,r=robust_fit(q.y,A,dn=DN.get(int(e),4.5)); L=mk(q.t,q.y,A,g,3.5/24,'x'); m=(L.D>0.6*L.full); d_=-(L.N/np.maximum(L.D,1e-9))[m]; sc=1.4826*np.median(np.abs(d_-np.median(d_)))
        if best is None or sc<best[0]: best=(sc,A,g,sg,dt)
    q.A,q.good,q.sg,q.dt=best[1:]; return q
def sff_quiet(e,c,ch,ts,H=4.2):
    """K2SFF curve of the aperture that is quietest (scatter of dips of this length) outside the claimed times"""
    h=fits.open(f'{B}data/sff/{e}-c{c:02d}.fits'); al=[]
    for x in range(1,min(22,len(h))):
        try: q=sff_campaign(e,c,ch,ext=x); l=lcset([q],H/24,None)[0]; m=(l.D>.5*l.full)&np.all([np.abs(l.tc-t)>.5 for t in ts] or [np.ones(len(l.tc),bool)],0); d=(-l.N/np.maximum(l.D,1e-9))[m]; al.append((float(np.std(d[np.abs(d-np.median(d))<6*1.4826*np.median(np.abs(d-np.median(d)))])),h[x].name,x,q))
        except Exception: pass
    al.sort(key=lambda a:a[0]); return al
MEM={}; WIN={901:.1601,903:.1601}   # the listed times of these two lines are 0.06 and 0.1 d away from the middle of a dip
def curves(e,c,ch=None,ts=()):
    ch=ch or CH[str(e)][str(c)]; Q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c]; own=[own_campaign(e,c,ch)]
    if (e,c) not in MEM: MEM[(e,c)]=sff_quiet(e,c,ch,ts)
    al=MEM[(e,c)]; S=[al[0][3]] if al else []; E=[eve_campaign(e,c,ch)]
    if len(ts): [regood(q,ts) for q in Q+own+S+E]
    f=lambda L:(lambda h,m=None:lcset(L,h/24,m or None)[0])
    return dict(PLD=lambda h,m=None:pld.pset(Q,h/24,m or None)[0],roll=f(own),K2SFF=f(S) if S else None,EVEREST=f(E)),Q[0],own[0],(S[0] if S else None),E[0]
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
    e,cl=EP[no]; ts=TIMES[no]; cut=CB.get(no,[]); P=ts[1]-ts[0]; cs=sorted(set(cl)); R=dict(no=no,epic=e,c=cl,times=ts,cut=cut); D={}
    for c in cs: tt=[t for t,x in zip(ts,cl) if x==c]; D[c]=curves(e,c,ts=tt)
    print(f"#{no} {e} C{'/'.join(map(str,cs))} dips at {' '.join(f'{t:.3f}' for t in ts)} (spacing {P:.3f} d) listed {DUR[no]} h; data "+', '.join(f'{D[c][1].t[0]:.2f}-{D[c][1].t[-1]:.2f}' for c in cs)+f"; cut out: {', '.join(f'{a[0]:.4f} d' for a in cut) or 'nothing'}; K2SFF aperture "+' '.join(f'c{c}: {MEM[(e,c)][0][1]} ({MEM[(e,c)][0][0]*1e6:.0f}; best-aperture curve {[a[0] for a in MEM[(e,c)] if a[2]==1][0]*1e6:.0f})' for c in cs)+f"; points given back {[D[c][1].nback for c in cs]}")
    NM=('PLD','roll','K2SFF','EVEREST'); LL={(nm,c):{h:D[c][0][nm](h,cut) for h in HH} for c in cs for nm in NM}; Z={k:{h:strength(v[h],[t for t,x in zip(ts,cl) if x==k[1]]) for h in HH} for k,v in LL.items()}; dips=[]
    for t,c in zip(ts,cl):
        b=(-99,)
        for h in HH:
            l=LL['PLD',c][h]; z=Z['PLD',c][h][0]; m=np.abs(l.tc-t)<=WIN.get(no,.0801); u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
            if u[i]>b[0]: b=(float(u[i]),h,float(l.tc[i]),float(-l.N[i]/l.D[i]))
        dips.append(b if b[0]>-90 else (np.nan,DUR[no],t,np.nan))
    hj=[]
    for h in HH:
        s=0
        for t,c in zip(ts,cl): l=LL['PLD',c][h]; z=Z['PLD',c][h][0]; m=np.abs(l.tc-t)<=WIN.get(no,.0801); s+=max(0,np.nanmax(np.where(m,z,-9)) if m.any() else -9)**2
        hj.append((s,h))
    H=max(hj)[1]; R['H']=H; R['dips']=dips; out={}
    for nm in NM:
        v=[]
        for t,c,b in zip(ts,cl,dips):
            l=LL[nm,c][H]; z,sz,ok=Z[nm,c][H]; ref=b[2] if nm!='PLD' else t; w=.0101 if nm!='PLD' else WIN.get(no,.0801); m=np.abs(l.tc-ref)<=w; u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
            if u[i]<-90: v.append((np.nan,np.nan,np.nan,t)); continue
            d=-l.N[i]/l.D[i]; v.append((float(d),float(abs(d/u[i])) if u[i] else np.nan,float(u[i]),float(l.tc[i])))
        out[nm]=v
    R['m']=out; J={}
    for nm in NM:
        x=[a for a in out[nm] if np.isfinite(a[0])]
        if not x: J[nm]=(np.nan,np.nan); continue
        W=[1/a[1]**2 for a in x]; dm=sum(a[0]*b for a,b in zip(x,W))/sum(W); er=1/np.sqrt(sum(W)); s=1.
        if len(cs)==1 and len(x)==len(ts):    # the same spacing moved over the whole curve
            l=LL[nm,cs[0]][H]; z=Z[nm,cs[0]][H][0]; w=l.D/l.seff**2; off=[int(round((t-ts[0])/l.step)) for t in ts]; i0=np.arange(0,len(l.tc)-off[-1]); num=sum(-l.N[i0+o]/l.seff**2 for o in off); den=sum(w[i0+o] for o in off); good=np.all([np.isfinite(z[i0+o]) for o in off],0)
            for t in ts:
                for o in off: good&=np.abs(l.tc[i0+o]-t)>.25
            v=(num/np.sqrt(den))[good]
            if len(v)>200:
                for _ in range(6): s=np.std(v); v=v[np.abs(v-v.mean())<4*s]
                idx=[int(round((a[3]-l.tc[0])/l.step)) for a in x]; nn_=sum(-l.N[i]/l.seff**2 for i in idx); de_=sum(w[i] for i in idx); J[nm]=(float(nn_/de_),float(nn_/np.sqrt(de_)/s)); continue
        J[nm]=(float(dm),float(dm/er))
    R['joint']=J; CNT={}
    for nm in NM:
        ZF={};ZB={};own_z=[]
        for c in cs: a=[np.where(np.isfinite(Z[nm,c][h][0]),Z[nm,c][h][0],0) for h in HH]; ZF[c]=np.max(a,0); ZB[c]=np.max([-x for x in a],0)
        for t,c in zip(ts,cl): tc=LL[nm,c][HH[0]].tc; m=np.abs(tc-t)<=WIN.get(no,.0801); own_z.append(float(ZF[c][m].max()) if m.any() else np.nan)
        lo=np.nanmin(own_z) if np.isfinite(own_z).any() else 9; dn=[];up=[]
        for c in cs: tc=LL[nm,c][HH[0]].tc; dn+=peaks(ZF[c],tc,1,min(lo,4.0),.35,[t for t,x in zip(ts,cl) if x==c]); up+=peaks(ZB[c],tc,1,min(lo,4.0),.35)
        dn.sort(key=lambda a:-a[1]); up.sort(key=lambda a:-a[1]); CNT[nm]=(own_z,[a for a in dn if a[1]>=lo],[a for a in up if a[1]>=lo],dn[:6],up[:5])
    R['cnt']=CNT; R['shape']={nm:[shape1(LL[nm,c][H],b[2],Z[nm,c][H][1]) for t,c,b in zip(ts,cl,dips)] for nm in NM}; R['thr']=[]
    for t,c,b,s in zip(ts,cl,dips,R['shape']['PLD']):
        Qp=D[c][1]; tg=Qp.t[Qp.good]; th=Qp.thr2; tc=b[2]; T=max(H,s['T'])/24; f=th[np.abs(th-tc)<T/2+.03]; rel=[round(float(x-tc)*24,1) for x in f]; g=np.sort(tg); inside=int(np.sum(np.abs(g-tc)<T/2)); full=T/CAD; gb=np.diff(g[(g>tc-T/2-.5)&(g<tc+T/2+.5)]); before=float(np.sum((g>tc-T/2-.25)&(g<tc-T/2))*CAD/.25); after=float(np.sum((g>tc+T/2)&(g<tc+T/2+.25))*CAD/.25); R['thr'].append(dict(rel=rel,inside=inside/full,maxgap=float(gb.max()*24) if len(gb) else 99,before=before,after=after,start=float(tc-tg[0]),end=float(tg[-1]-tc)))
    R['nothr']={'PLD':[],'roll':[]}
    for t,c,(k,_) in zip(ts,cl,enumerate(ts)):
        Qp,own=D[c][1],D[c][2]; th=Qp.thr2; near=lambda q:np.min(np.abs(q.t[:,None]-th[None,:]),1)<1.6*CAD
        for nm,q in (('PLD',Qp),('roll',own)):
            g=q.good&~near(q); x=out[nm][k]; l0=LL[nm,c][H]; sz=Z[nm,c][H][1]
            if cut: g&=~in_dips(q.t,cut,.03)
            l=pld.mkb(q.t,q.y,q.A,q.pen,g,H/24,'x') if nm=='PLD' else mk(q.t,q.y,q.A,g,H/24,'x')
            if not np.isfinite(x[0]): R['nothr'][nm].append((np.nan,np.nan)); continue
            i=int(round((x[3]-l.tc[0])/l.step)); R['nothr'][nm].append((float(-l.N[i]/l.D[i]),float(l0.seff*sz/np.sqrt(l.D[i]))) if l.D[i]>=0.25*l.full else (np.nan,np.nan))
    def meas(t,nm):
        for c in cs:
            l=LL[nm,c][H]; z=Z[nm,c][H][0]; i=int(round((t-l.tc[0])/l.step))
            if 0<=i<len(l.tc) and np.isfinite(z[i]) and z[i]: d=-l.N[i]/l.D[i]; return float(d),float(abs(d/z[i]))
        return None
    t0=dips[0][2]; P1=dips[1][2]-dips[0][2]; R['P']=P1; lab=[]; lo=min(D[c][1].t[0] for c in cs); hi=max(D[c][1].t[-1] for c in cs)
    for m in (1,2,3,4,5,6):
        for k in range(-30,40):
            if m>1 and np.gcd(abs(k),m)>1: continue
            t=t0+k*P1/m
            if (m==1 and any(abs(t-b[2])<.05 for b in dips)) or not (lo-.05<t<hi+.05): continue
            lab.append((m,k,t,meas(t,'PLD'),meas(t,'K2SFF')))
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
    print(f"   other places of the clock {R['P']:.3f} d: "+' '.join(f"[{'P' if m==1 else 'P/'+str(m)} {t:.2f}: "+(f"{p(q[0])}+-{p(q[1])}" if q else 'no data')+(f" S {p(qs[0])}+-{p(qs[1])}" if qs else '')+']' for m,k,t,q,qs in R['frac'] if m<=4),flush=True)
if __name__=='__main__':
    for no in [int(x) for x in sys.argv[1:]] or list(TIMES):
        try: run(no)
        except Exception as ex:
            import traceback; traceback.print_exc()
