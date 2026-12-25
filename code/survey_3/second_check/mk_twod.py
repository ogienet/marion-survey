"""makes twod.py out of two.py: the same measurement for list D, where the two dips can lie in two separate halves of a campaign, with EVEREST as a fourth curve"""
s=open('two.py').read()
def rep(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a[:60]); s=s.replace(a,b)
rep("os.environ['K2LIST']='out/list_b.csv'","os.environ['K2LIST']='out/list_d.csv'")
rep("TW=list(csv.DictReader(open(B+'list_two.csv')))","TW=list(csv.DictReader(open(B+'list_d.csv')))")
rep("EP={int(r['no']):(int(r['epic']),int(r['campaigns'])) for r in TW}","EP={int(r['no']):(int(r['epic']),[(111 if float(r[k])<2848.5 else 112) if r['campaigns']=='11' else int(r['campaigns']) for k in ('t1_bkjd','t2_bkjd')]) for r in TW}")
i=s.index("def curves("); j=s.index("def strength("); s=s[:i]+'''def eve_campaign(e,c,ch,col='FLUX'):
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
MEM={}
def curves(e,c,ch=None,ts=()):
    ch=ch or CH[str(e)][str(c)]; Q=[q for q in pickle.load(open(f'{B}out/Q_{e}.pkl','rb')) if q.c==c]; own=[own_campaign(e,c,ch)]
    if (e,c) not in MEM: MEM[(e,c)]=sff_quiet(e,c,ch,ts)
    al=MEM[(e,c)]; S=[al[0][3]] if al else []; E=[eve_campaign(e,c,ch)]
    if len(ts): [regood(q,ts) for q in Q+own+S+E]
    f=lambda L:(lambda h,m=None:lcset(L,h/24,m or None)[0])
    return dict(PLD=lambda h,m=None:pld.pset(Q,h/24,m or None)[0],roll=f(own),K2SFF=f(S) if S else None,EVEREST=f(E)),Q[0],own[0],(S[0] if S else None),E[0]
'''+s[j:]
i=s.index("def run(no,verbose=True):"); s=s[:i]+'''def run(no,verbose=True):
    e,cl=EP[no]; ts=TIMES[no]; cut=CB.get(no,[]); P=ts[1]-ts[0]; cs=sorted(set(cl)); R=dict(no=no,epic=e,c=cl,times=ts,cut=cut); D={}
    for c in cs: tt=[t for t,x in zip(ts,cl) if x==c]; D[c]=curves(e,c,ts=tt)
    print(f"#{no} {e} C{'/'.join(map(str,cs))} dips at {' '.join(f'{t:.3f}' for t in ts)} (spacing {P:.3f} d) listed {DUR[no]} h; data "+', '.join(f'{D[c][1].t[0]:.2f}-{D[c][1].t[-1]:.2f}' for c in cs)+f"; cut out: {', '.join(f'{a[0]:.4f} d' for a in cut) or 'nothing'}; K2SFF aperture "+' '.join(f'c{c}: {MEM[(e,c)][0][1]} ({MEM[(e,c)][0][0]*1e6:.0f}; best-aperture curve {[a[0] for a in MEM[(e,c)] if a[2]==1][0]*1e6:.0f})' for c in cs)+f"; points given back {[D[c][1].nback for c in cs]}")
    NM=('PLD','roll','K2SFF','EVEREST'); LL={(nm,c):{h:D[c][0][nm](h,cut) for h in HH} for c in cs for nm in NM}; Z={k:{h:strength(v[h],[t for t,x in zip(ts,cl) if x==k[1]]) for h in HH} for k,v in LL.items()}; dips=[]
    for t,c in zip(ts,cl):
        b=(-99,)
        for h in HH:
            l=LL['PLD',c][h]; z=Z['PLD',c][h][0]; m=np.abs(l.tc-t)<=.0801; u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
            if u[i]>b[0]: b=(float(u[i]),h,float(l.tc[i]),float(-l.N[i]/l.D[i]))
        dips.append(b if b[0]>-90 else (np.nan,DUR[no],t,np.nan))
    hj=[]
    for h in HH:
        s=0
        for t,c in zip(ts,cl): l=LL['PLD',c][h]; z=Z['PLD',c][h][0]; m=np.abs(l.tc-t)<=.0801; s+=max(0,np.nanmax(np.where(m,z,-9)) if m.any() else -9)**2
        hj.append((s,h))
    H=max(hj)[1]; R['H']=H; R['dips']=dips; out={}
    for nm in NM:
        v=[]
        for t,c,b in zip(ts,cl,dips):
            l=LL[nm,c][H]; z,sz,ok=Z[nm,c][H]; ref=b[2] if nm!='PLD' else t; w=.0101 if nm!='PLD' else .0801; m=np.abs(l.tc-ref)<=w; u=np.where(m&np.isfinite(z),z,-99); i=int(np.argmax(u))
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
        for t,c in zip(ts,cl): tc=LL[nm,c][HH[0]].tc; m=np.abs(tc-t)<=.0801; own_z.append(float(ZF[c][m].max()) if m.any() else np.nan)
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
'''+s[s.index("def show(R):"):]
rep("for m,k,t,q,qs in R['frac'])","for m,k,t,q,qs in R['frac'] if m<=4)")
open('twod.py','w').write(s)
s=open('twod.py').read()
n=s.count('<=.0801'); s=s.replace('<=.0801','<=WIN.get(no,.0801)').replace("w=.0101 if nm!='PLD' else .0801;","w=.0101 if nm!='PLD' else WIN.get(no,.0801);"); print('windows',n)
s=s.replace("MEM={}\n","MEM={}; WIN={901:.1601,903:.1601}   # the listed times of these two lines are 0.06 and 0.1 d away from the middle of a dip\n",1)
open('twod.py','w').write(s)
