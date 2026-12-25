# Gaia DR4 (Dec 2026) epoch photometry of stars near a candidate: does any of them eclipse at our period?
import urllib.request, urllib.parse, urllib.error, io, time, os, hashlib, numpy as np, pandas as pd
import concurrent.futures as cf
CD='/home/claude/marion/k2/g4/'
def tap(q,t=120,tries=4,url='https://gea.esac.esa.int/tap-server/tap/sync'):
    d=urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}).encode(); err=''
    for k in range(tries):
        try: return urllib.request.urlopen(url,d,timeout=t).read().decode()
        except urllib.error.HTTPError as e:
            body=e.read().decode(errors='replace'); err=f'{e.code} {body[:200]}'
            if e.code in (400,404): raise RuntimeError(body[:800])
        except Exception as e: err=str(e)
        time.sleep(4+8*k)
    raise RuntimeError('gave up: '+err)
def ids(dr3):
    f=CD+'ids.csv'; have=pd.read_csv(f,dtype=str) if os.path.exists(f) else pd.DataFrame(columns=['dr3','dr4']); m=dict(zip(have.dr3,have.dr4)); need=[str(x) for x in dr3 if str(x) not in m]
    for i in range(0,len(need),100):
        d=pd.read_csv(io.StringIO(tap(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(need[i:i+100])})")),dtype={'dr3_source_id':str,'dr4_source_id':str,'source_id':str}); c='source_id' if 'source_id' in d else 'dr4_source_id'
        d['ok']=d.probable_match.astype(str).str.lower().isin(['true','t','1']) if 'probable_match' in d else True; d=d.sort_values(['dr3_source_id','ok','angular_distance'],ascending=[True,False,True]).drop_duplicates('dr3_source_id')
        for a,b in zip(d.dr3_source_id,d[c]): m[str(a)]=str(b)
        for a in need[i:i+100]: m.setdefault(a,'0')
    pd.DataFrame(dict(dr3=list(m),dr4=list(m.values()))).to_csv(f,index=False); return {str(x):m[str(x)] for x in dr3}
def epoch(sid):
    f=f'{CD}{sid}.csv'
    if not os.path.exists(f):
        u='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'RETRIEVAL_TYPE':'EPOCH_PHOTOMETRY','ID':f'Gaia DR4 {sid}','RELEASE':'Gaia DR4','FORMAT':'csv','DATA_STRUCTURE':'DATAMODEL_STANDARD'}); b=None
        for k in range(3):
            try: b=urllib.request.urlopen(u,timeout=90).read(); break
            except urllib.error.HTTPError as e:
                if e.code in (400,404): break
            except Exception: pass
            time.sleep(3+4*k)
        if not b: return None
        open(f,'wb').write(b)
    try: d=pd.read_csv(f)
    except Exception: return None
    if 'g_obs_time' not in d: return None
    d['btjd']=d.g_obs_time+2455197.5-2457000.0-19.5/86400; return d
def fold(d,P,T0,dur,need,eP=0.):
    """best eclipse consistent with our clock. returns n in dip, mean dip, error, n points, sd, deepest three points"""
    c=[x for x in ('g_transit_flux','g_flux','g_flux_mean') if x in d]
    if not c: return None
    y=pd.to_numeric(d[c[0]],errors='coerce').values.astype(float); t=d.btjd.values; g=np.isfinite(y)&np.isfinite(t)&(y>0); y=y[g];t=t[g]
    if len(y)<8: return None
    m=np.median(y); y=y/m-1; sd=1.4826*np.median(np.abs(y-np.median(y))); ph=(t-T0+P/2)%P-P/2; tol=dur/2+eP*np.abs((t-T0)/P); i=np.abs(ph)<=dur/2; j=(np.abs(ph)>tol)
    return dict(n=len(y),sd=sd,nin=int(i.sum()),dip=float(-y[i].mean()) if i.any() else np.nan,edip=float(sd/np.sqrt(max(i.sum(),1))),low=np.sort(y)[:3].round(3).tolist(),nlow=int((y<-max(5*sd,.6*need)).sum()),lowph=[round(float(p/P),3) for p in ph[y<-max(5*sd,.6*need)][:6]])
def rivals(tab,P,T0,dur,eP=0.,nmax=25,dmax=16.):
    """tab: output of vet2.whichstar; checks each star that could still be the source"""
    r=tab[(tab.need_depth>0)&(tab.need_depth<1.0)&(tab.dchi<dmax)&(tab.sep>0.5)].sort_values('dchi').head(nmax)
    if not len(r): return []
    M=ids(list(r.source_id)); out=[]
    with cf.ThreadPoolExecutor(6) as ex: E=list(ex.map(lambda s: epoch(M[str(s)]) if M.get(str(s),'0')!='0' else None,r.source_id))
    for x,e in zip(r.itertuples(),E): out.append((x.source_id,round(x.sep,1),round(x.T,2),round(x.need_depth,4),round(x.dchi,1),None if e is None else fold(e,P,T0,dur,x.need_depth,eP)))
    return out
