# Marion Survey: look at one signal in the raw TESS pixels of every sector. Is the dip there, and which star makes it?
import os, sys, io, time, threading, numpy as np, pandas as pd, warnings
import concurrent.futures as cf
warnings.filterwarnings('ignore')
D=os.path.dirname(os.path.abspath(__file__))+os.sep; sys.path.insert(0,D); import mdata as X
V=D+'vet'+os.sep; os.makedirs(V,exist_ok=True); ZP=20.44; _W={}; _L=threading.Lock()
def tab(s,cam,ccd):
    k=(int(s),int(cam),int(ccd))
    with _L:
        if k in _W: return _W[k]
    T=X.table(*k); w=X.wcs(T) if T else None
    with _L:
        if len(_W)>400: _W.clear()
        _W[k]=(T,w)
    return T,w
def ipac(t):
    L=t.split('\n'); h=[i for i,x in enumerate(L) if x.startswith('|')]
    if not h: return pd.DataFrame()
    e=[i for i,ch in enumerate(L[h[0]]) if ch=='|']; nm=[L[h[0]][a+1:b].strip() for a,b in zip(e[:-1],e[1:])]
    return pd.DataFrame([[x[a:b+1].strip() for a,b in zip(e[:-1],e[1:])] for x in L[h[-1]+1:] if x.strip()],columns=nm)
def gaia_cone(ra,dec,r=63.):
    """Gaia DR3 stars around a position with an estimated TESS magnitude"""
    f=f'{V}g{ra:.4f}_{dec:.4f}.csv'
    if not os.path.exists(f):
        cols=['source_id','ra','dec','pmra','pmdec','parallax','parallax_error','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','ruwe']; d=None
        u=f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=gaia_dr3_source&spatial=cone&radius={r:.0f}&radunits=arcsec&objstr={ra:.6f}{'%2B' if dec>=0 else '-'}{abs(dec):.6f}&outfmt=1&selcols={','.join(cols)}".replace('objstr='+f'{ra:.6f}','objstr='+f'{ra:.6f}+')
        for k in range(4):
            try:
                q=X.S().get(u,timeout=40)
                if q.status_code==200:
                    x=ipac(q.text)
                    if 'source_id' in x and len(x): d=x[cols].copy(); break
            except Exception: pass
            time.sleep(2+3*k)
        if d is None: return None
        d['source_id']=d.source_id.str.strip()
        for c in cols[1:]: d[c]=pd.to_numeric(d[c],errors='coerce')
        d.to_csv(f,index=False)
    d=pd.read_csv(f,dtype={'source_id':str}); c=(d.phot_bp_mean_mag-d.phot_rp_mean_mag).fillna(1.2).clip(-.2,4.5); d['T']=d.phot_g_mean_mag-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473; d['T']=d['T'].fillna(d.phot_g_mean_mag-0.6); return d
def sector(a):
    s,cam,ccd,x,y,P,T0,dur,km,tm,G,half=a
    try:
        T,w=tab(s,cam,ccd)
        if T is None: return dict(s=s,err='no table')
        p=X.pixrows(T,x,y,half,half)
        if p is None: return dict(s=s,err='no pixels')
        f,(cx,cy),(ny,nx)=p; t=T['t']; good=np.isfinite(t)&((T['q']&X.BAD)==0)&(t>0)
        if good.sum()<200: return dict(s=s,err='no good data')
        cad=np.median(np.diff(t[good][:400])); dt=1800/86400. if cad>0.015 else X.DT; tt=t[good]; i=np.rint((tt-tt[0])/dt).astype(int); n=i[-1]+1; st=np.r_[0,np.flatnonzero(np.diff(i))+1]; ii=i[st]; k=np.zeros(n,int); k[ii]=np.diff(np.r_[st,len(i)])
        H=np.add.reduceat(f[:,good],st,axis=1)/k[ii]; g=np.zeros((n,f.shape[0]),'f4'); g[ii]=H.T; ok=k>=(2 if cad<0.005 else 1); fin=np.isfinite(g).all(1); ok&=fin; g[~fin]=0; yy,xx=np.mgrid[:ny,:nx]; r=np.hypot(xx-cx,yy-cy).ravel(); med=np.median(g[ok],0)
        F0=10**(-0.4*(tm-ZP)); pr=X.prf(ny,nx,cx,cy).ravel(); ring=np.where(r>3.2)[0]; lo=ring[np.argsort(med[ring])[:max(12,int(.55*len(ring)))]]; bg=X.smooth_bg(np.median(g[:,lo],1),ok); best=None
        for rad in (1.1,1.6,2.2):
            ap=r<=rad
            if ap.sum()<3: ap=r<=1.6
            v=g[:,ap].sum(1)-bg*ap.sum(); m=np.median(v[ok])
            if not m>0: continue
            v=np.where(ok,v/m-1,0); rc,res,ww,info=X.clean(v.astype('f4'),ok,dt,km)
            if rc: continue
            dil=float(np.clip(m/max(F0*pr[ap].sum(),1e-9),0.8,500.)); q=float(info[0])*dil
            if best is None or q<best[0]: best=(q,rad,res*dil,np.where(ww>0,dil/np.sqrt(np.maximum(ww,1e-12)),0),dil)
        out=dict(s=int(s))
        if best is not None:
            nz,rad,res,sg,dil=best; tg=tt[0]+np.arange(n)*dt; ph=(tg-T0+P/2)%P-P/2; cyc=np.floor((tg-T0)/P+.5); ov=np.clip((dur/2+dt/2-np.abs(ph))/dt,0,1); wt=np.where(sg>0,1/np.maximum(sg,1e-9)**2,0); N=-(res*wt*ov); De=wt*ov*ov; ev=[]
            for q in np.unique(cyc[(ov>0)&(sg>0)]):
                j=cyc==q
                if De[j].sum()>0: ev.append((int(q),float(N[j].sum()/De[j].sum()),float(1/np.sqrt(De[j].sum()))))
            out.update(noise=nz,rad=rad,dil=dil,ev=ev,lc=(float(tt[0]),float(dt),res.astype('f4'),sg.astype('f4')))
            if De.sum()>0: out.update(d=float(N.sum()/De.sum()),e=float(1/np.sqrt(De.sum())))
        # image of what is missing during the dip, with the stretches next to each dip as the comparison
        ph=(t-T0+P/2)%P-P/2; cyc=np.floor((t-T0)/P+.5); h=dur/2; win=min(max(2.2*dur,.11),.45*P); A=0;Vv=0;nn=0;ntr=0
        for q in np.unique(cyc[good&(np.abs(ph)<h)]):
            c=T0+q*P; a_=good&(np.abs(t-c)<max(h-.3*cad,.35*h)); o=good&(np.abs(t-c)<h+win)&(np.abs(t-c)>h+.7*cad+.06*dur); bl=o&(t<c); br=o&(t>c)
            if a_.sum()<max(1,.4*dur/cad) or bl.sum()<max(1,.25*win/cad) or br.sum()<max(1,.25*win/cad): continue
            I=f[:,a_].mean(1); O=.5*(f[:,bl].mean(1)+f[:,br].mean(1)); va=f[:,o].var(1)*(1/a_.sum()+.25/bl.sum()+.25/br.sum()); A=A+a_.sum()*(O-I); Vv=Vv+a_.sum()**2*va; nn+=a_.sum(); ntr+=1
        if ntr:
            De_=A/nn; E=np.sqrt(Vv)/nn; m=(r<=3.7)&np.isfinite(De_)&(E>0); fl=np.nanmedian(E[m]); W=1/(E[m]**2+(.25*fl)**2); d=De_[m]; y_=d-(d*W).sum()/W.sum(); dy=X.yr(s)-2016.; al,de=X.pm(G.ra.values,G.dec.values,G.pmra.values,G.pmdec.values,dy); xy=w.all_world2pix(np.stack([al,de],1),0,quiet=True); sx=np.zeros(len(G)); sy=np.zeros(len(G)); c0=int(np.clip(round(x),half+44,T['nc']-45-half))-half; r0=int(np.clip(round(y),half,T['nr']-31-half))-half
            for j in range(len(G)):
                u,v=xy[j,0]-c0,xy[j,1]-r0
                if not(-3<u<nx+2 and -3<v<ny+2): continue
                q=X.prf(ny,nx,u,v).ravel()[m]; q=q-(q*W).sum()/W.sum(); sx[j]=(q*q*W).sum(); sy[j]=(q*y_*W).sum()
            out.update(sx=sx,sy=sy,y2=float((y_*y_*W).sum()),npx=int(m.sum()-1),ntr=ntr)
        return out
    except Exception as e: return dict(s=s,err=repr(e)[:150])
def check(s,rows,P,T0,dur,nthr=16,maxsec=60,half=5):
    """s: star row (tid,ra,dec,pmra,pmdec,T,kmin); rows: its places on the detectors (s,cam,ccd,x,y). returns a summary, the table of possible culprits, and every sector"""
    a,b=X.pm(s.ra,s.dec,s.pmra,s.pmdec,16.); G=gaia_cone(float(a),float(b))
    if G is None: return None
    G=G[G['T']<float(s['T'])+9.].reset_index(drop=True); G['sep']=3600*np.hypot((G.ra-a)*np.cos(np.radians(b)),G.dec-b); km=max(.3,2.6*dur); rows=rows.sort_values('s')
    if len(rows)>maxsec: rows=rows.iloc[-maxsec:]
    J=[(int(r.s),int(r.cam),int(r.ccd),float(r.x),float(r.y),P,T0,dur,km,float(s['T']),G,half) for r in rows.itertuples()]
    with cf.ThreadPoolExecutor(nthr) as ex: R=list(ex.map(sector,J))
    o=dict(tid=int(s.tid) if 'tid' in s else int(s.name),P=P,T0=T0,durh=dur*24,nsec=sum('d' in r for r in R),nerr=sum('err' in r for r in R))
    def comb(f):
        v=np.array([(r['d'],r['e']) for r in R if 'd' in r and f(r['s'])])
        if not len(v): return np.nan,np.nan
        w=1/v[:,1]**2; return (v[:,0]*w).sum()/w.sum(),1/np.sqrt(w.sum())
    for nm,f in (('all',lambda q:True),('old',lambda q:q<87),('new',lambda q:q>86)): d,e=comb(f); o['d'+nm]=d*1e6; o['e'+nm]=e*1e6
    I=[r for r in R if 'sx' in r]; t=None
    if I:
        XX=sum(r['sx'] for r in I); XY=sum(r['sy'] for r in I); Y2=sum(r['y2'] for r in I); npx=sum(r['npx'] for r in I)-len(I); A=np.where(XX>0,XY/np.maximum(XX,1e-30),0); eA=1/np.sqrt(np.maximum(XX,1e-30)); chi=Y2-np.where(A>0,XY**2/np.maximum(XX,1e-30),0); F=10**(-.4*(G['T'].values-ZP)); k=int(np.argmin(G.sep.values)); sc=max(1.,chi.min()/max(npx,1)); t=G.copy(); t['need']=A/F; t['snr']=A/eA/np.sqrt(sc); t['dchi']=(chi-chi[k])/sc; me=t.iloc[k]
        riv=t[(t.need>0)&(t.need<1)&(t.sep>.6)].sort_values('dchi'); o.update(dimg=me.need*1e6,simg=me.snr,nim=len(I),ntr=sum(r['ntr'] for r in I),rchi=chi.min()/max(npx,1),nbet=int((riv.dchi<0).sum()),nriv=int((riv.dchi<9).sum()),ruwe=float(me.ruwe))
        if len(riv): b=riv.iloc[0]; o.update(riv=b.source_id,rsep=float(b.sep),rT=float(b['T']),rneed=float(b.need),rdchi=float(b.dchi))
        t=t.sort_values('dchi')
    return o,t,R
def line(o):
    g=lambda k,f='.0f': format(o.get(k,np.nan),f)
    return f"{o['tid']} P={o['P']:.5f} | all {g('dall')}+-{g('eall')} ({o['dall']/o['eall']:.1f}) old {g('dold')}+-{g('eold')} new {g('dnew')}+-{g('enew')} ({o['dnew']/o['enew']:.1f}) ppm, {o['nsec']} sectors | images {g('dimg')} ({g('simg','.1f')} sigma) fit {g('rchi','.2f')}, stars fitting better {o.get('nbet')}, close {o.get('nriv')}, best rival {g('rsep','.1f')} arcsec T {g('rT','.1f')} needs {g('rneed','.3f')} dchi {g('rdchi','.1f')} ruwe {g('ruwe','.2f')}"
