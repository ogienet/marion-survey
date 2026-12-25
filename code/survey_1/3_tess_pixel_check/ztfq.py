# ZTF DR23 light curves of a few stars, read straight from the public bulk files: does a neighbour eclipse at a candidate's clock?
import os,sys,io,time,math,warnings,numpy as np,pandas as pd,requests; warnings.filterwarnings('ignore')
sys.path.insert(0,'/home/claude/marion/wd/code'); C='/home/claude/marion/g4/ztf/'; os.makedirs(C,exist_ok=True)
import concurrent.futures as cf
_Z=[None]
def Z():
    if _Z[0] is None: import ztf_lc; _Z[0]=ztf_lc
    return _Z[0]
def objs(ra,dec,r=1.6):
    """ZTF object numbers within r arcsec (position for 2019)"""
    s=f"SELECT oid,ra,dec,fid,nobs,ngoodobs,refmag,medianmag,magrms FROM ztf_objects_dr23 WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{r/3600:.6f}))=1"
    for k in range(4):
        try:
            q=requests.get('https://irsa.ipac.caltech.edu/TAP/sync',params={'QUERY':s,'FORMAT':'csv'},timeout=120)
            if q.status_code==200 and q.text[:3]=='oid': return pd.read_csv(io.StringIO(q.text))
        except Exception: pass
        time.sleep(2+3*k)
    return None
def lc(ra,dec,r=1.6):
    f=f'{C}{ra:.5f}_{dec:.5f}.parquet'
    if os.path.exists(f): return pd.read_parquet(f)
    o=objs(ra,dec,r)
    if o is None: return None
    o=o[o.nobs>=20]; R=[]
    if len(o):
        no,npx=Z().partition(o.ra.values,o.dec.values)
        for (a,b),g in o.assign(o_=no,p_=npx).groupby(['o_','p_']):
            if a<0: continue
            try: d=Z().fetch_group(int(a),int(b),[int(v) for v in g.oid])
            except Exception as e: print('   read failed',repr(e)[:100]); continue
            for k,v in d.items():
                if all(v.get(c) is not None for c in ('hmjd','mag','catflags')): R.append(pd.DataFrame(dict(oid=k,fid=int(g[g.oid==k].fid.iloc[0]),hmjd=v['hmjd'],mag=v['mag'],fl=v['catflags'])))
    d=pd.concat(R) if R else pd.DataFrame(dict(oid=[],fid=[],hmjd=[],mag=[],fl=[])); d.to_parquet(f); return d
def dip(ra,dec,P,T0,dh,need,name='',r=1.6):
    """T0 in BTJD. mean dip at the clock, compared with the same measurement at other phases"""
    d=lc(ra,dec,r)
    if d is None: return f'   {name}: ZTF query failed'
    d=d[d.fl<32768]; y=[];t=[];e=[]
    for o,g in d.groupby('oid'):
        if len(g)<20: continue
        m=g.mag.values.astype(float); f=10**(-.4*(m-np.median(m)))-1; s=max(1.4826*np.median(np.abs(f-np.median(f))),.004); y.append(f); t.append(g.hmjd.values+2400000.5-2457000.0+15/86400.); e.append(np.full(len(f),s))
    if not y: return f'   {name}: no ZTF light curve'
    y,t,e=map(np.concatenate,(y,t,e)); ok=np.abs(y)<6*e+1.3*need; w=1/e**2; ph=np.abs((t-T0+P/2)%P-P/2); i=(ph<dh/48)&ok
    m=lambda j:(-(y[j]*w[j]).sum()/w[j].sum(),1/math.sqrt(w[j].sum())) if j.any() else (np.nan,np.nan); a,b=m(i); B=[]; rg=np.random.default_rng(1)
    for x in rg.uniform(dh/24,P-dh/24,300):
        j=(np.abs((t-T0-x+P/2)%P-P/2)<dh/48)&ok
        if j.sum()>=3: B.append(m(j)[0])
    sc=np.std(B) if len(B)>20 else np.nan; return f'   {name}: ZTF {len(y)} points, {int(i.sum())} in the dip: {a:.4f}+-{b:.4f} (scatter elsewhere {sc:.4f}); needs {need:.4f}'+(f' -> {(need*.6-a)/max(b,sc if sc==sc else b):.1f} sigma below 60% of what is needed' if i.any() else '')
