# Marion Survey: turn raw search results into a ranked list: sizes, habitable zone, shared clocks, already reported or not
import os, sys, numpy as np, pandas as pd
D=os.path.dirname(os.path.abspath(__file__))+os.sep
def table(R,g):
    """R: list of star results; g: star table (tid index or column)"""
    if 'tid' in g: g=g.set_index('tid')
    rows=[]
    for r in R:
        for q in r.get('rec',[]):
            d=dict(tid=r['tid'],nchunk=r['n'],ngood=r['ngood'],Tb=r['Tb'],nrot_all=len(r.get('rot',[])),nlone=len(r.get('lone',[]))); d.update(q); rows.append(d)
    t=pd.DataFrame(rows)
    if not len(t): return t
    t=t.join(g[[c for c in ('ra','dec','pmra','pmdec','plx','T','R','M','teff','contratio','P_rv','P_rg','P_mg','P_em','gaia','K','disp','kmin') if c in g]],on='tid')
    t['eS']=t.S/t.beta; t['eS1']=t.S1/t.beta; t['sig12']=np.abs(t.d1-t.d2)/np.hypot(t.e1,t.e2)/t.beta; t['fpos']=t.npos/t.nsec; t['sigon']=np.abs(t.dold-t.dnew)/np.hypot(t.eold,t.enew)/t.beta; t['Snew']=t.dnew/t.enew/t.beta; t['Sold']=t.dold/t.eold/t.beta
    a=4.2083*t.M**(1/3)*t.P**(2/3); t['T14max']=24*t.P/np.pi*np.arcsin(np.minimum(1,(t.R+t.Rp*0.0091577)/a)); t['durh']=t.dur*24; L=t.R**2*(t.teff.fillna(3200)/5772)**4; t['S_earth']=L/(a*0.00465047)**2; t['hz']=np.where((t.P>=t.P_rg)&(t.P<=t.P_mg),'cons',np.where((t.P>=t.P_rv)&(t.P<=t.P_em),'opt',''))
    return t
def clocks(t,tol=3e-4,ttol=0.06):
    """signals on different stars that share a period (or 2:1) and a dip time: one source, many victims; also the nearest such partner on the sky"""
    t=t.sort_values('eS',ascending=False).reset_index(drop=True); n=np.zeros(len(t),int); near=np.full(len(t),np.nan); P=t.P.values; T=t.T0.values; o=np.argsort(P); Ps=P[o]; ra=np.radians(t.ra.values); de=np.radians(t.dec.values); tid=t.tid.values
    for f in (1.,2.,.5):
        for i in range(len(t)):
            a=np.searchsorted(Ps,P[i]*f*(1-tol)); b=np.searchsorted(Ps,P[i]*f*(1+tol))
            for j in o[a:b]:
                if tid[j]==tid[i]: continue
                p=min(P[i],P[j]); d=abs((T[i]-T[j]+p/2)%p-p/2)
                if d<max(ttol,0.02*p):
                    n[i]+=1; s=np.degrees(2*np.arcsin(np.sqrt(np.sin((de[i]-de[j])/2)**2+np.cos(de[i])*np.cos(de[j])*np.sin((ra[i]-ra[j])/2)**2)))
                    if not near[i]<s: near[i]=s
    t['nshare']=n; t['near']=near; return t
def pairs(t):
    """two signals of one star at the same period, half a turn apart, or at 2:1: an eclipsing pair rather than a planet"""
    t=t.copy(); fl=np.zeros(len(t),bool)
    for _,g in t.groupby('tid'):
        if len(g)<2: continue
        for i in g.index:
            for j in g.index:
                if i==j: continue
                for f in (1.,.5,2.):
                    if abs(t.P[i]*f/t.P[j]-1)<4e-4: fl[t.index.get_loc(i)]=True
    t['pair']=fl; return t
def cuts(t,smin=7.):
    c=(t.eS>=smin)&(t.eS1>=.75*smin)&(t.ntr>=3)&((t.chi<2.2)|(t.S>14)&(t.chi<4))&((t.oe.fillna(0)<3.3))&(t.S2<np.maximum(3.8,.35*t.S))&(t.S2>-0.45*t.S)&(t.fpos>=0.6)&(t.sig12.fillna(0)<3.6)&(t.nshare<=1)&(t.durh<1.5*t.T14max+.17)&(t.Rp<4)
    if 'H' in t: c&=~((t.H.fillna(0)>0.8*t.S**2)&(t.P<3))
    if 'pair' in t: c&=~t.pair
    return c
def known(t,only=None):
    """has anybody reported this signal? fills status, verdict, mentions"""
    sys.path.insert(0,D+'known'); import check
    st=[];vd=[];mn=[];mx=[];ef=[]
    for k,(i,p) in enumerate(zip(t.tid,t.P)):
        if only is not None and not only.iloc[k]: st.append('');vd.append('');mn.append(0);mx.append(None);ef.append(False); continue
        a=check.known(tic=int(i),period=float(p),online=False).attrs; st.append(a['status']); vd.append(a['verdict']); mn.append(len(a['mentions'])); mx.append(a['others_max_sector']); ef.append(a['eclipse_flag'])
    t=t.copy(); t['status']=st; t['verdict']=vd; t['mentions']=mn; t['maxsec']=mx; t['ecl']=ef; return t
C=['tid','T','R','P','T0','eS','S','beta','ntr','nsec','nnew','chi','oe','S2','durh','T14max','Rp','hz','S_earth','Sold','Snew','sig12','sigon','nrot','nshare','status']
def show(t,n=60,cols=C):
    pd.set_option('display.width',300); pd.set_option('display.max_columns',60); d=t[[c for c in cols if c in t]].head(n).copy(); r=dict(T=2,R=3,P=5,T0=3,eS=1,S=1,beta=2,chi=2,oe=1,S2=1,durh=2,T14max=2,Rp=2,S_earth=2,Sold=1,Snew=1,sig12=1,sigon=1)
    return d.round({k:v for k,v in r.items() if k in d}).to_string(index=False)
