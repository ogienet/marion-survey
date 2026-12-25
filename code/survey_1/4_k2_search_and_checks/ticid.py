# TIC number of each candidate by position and brightness (MAST TIC catalogue), saved in data/tic_ids.json
import sys,json,os,urllib.request,urllib.parse,numpy as np,pandas as pd; W='/home/claude/marion/k2/'; F=W+'data/tic_ids.json'
def cone(ra,dec,r=0.006):
    q={'service':'Mast.Catalogs.Tic.Cone','format':'json','params':{'ra':float(ra),'dec':float(dec),'radius':r},'pagesize':200,'page':1}
    b=urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',data=urllib.parse.urlencode({'request':json.dumps(q)}).encode(),headers={'Content-type':'application/x-www-form-urlencoded','Accept':'text/plain','User-Agent':'Mozilla/5.0'}),timeout=90).read(); return json.loads(b)['data']
if __name__=='__main__':
    S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); T=json.load(open(F)) if os.path.exists(F) else {}
    for a in sys.argv[1:]:
        if a in T: continue
        x=S.loc[int(a)]; dt=2000.-x.ref_epoch; ra=x.ra+np.nan_to_num(x.pmra)*dt/3.6e6/np.cos(np.radians(x.dec)); de=x.dec+np.nan_to_num(x.pmdec)*dt/3.6e6
        try: d=cone(ra,de)
        except Exception as z: print(a,'failed',repr(z)[:150]); continue
        c=[(np.hypot((q['ra']-ra)*np.cos(np.radians(de)),q['dec']-de)*3600,q) for q in d]; c=[(s,q) for s,q in c if s<4 and q.get('GAIAmag') is not None and abs(q['GAIAmag']-x.G)<1.2 and q.get('disposition') not in('ARTIFACT','DUPLICATE')]; c.sort(key=lambda v:v[0])
        if c: T[a]=dict(tic=int(c[0][1]['ID']),sep=round(c[0][0],2),Tmag=c[0][1]['Tmag'],G=c[0][1]['GAIAmag']); print(a,T[a])
        else: print(a,'no match',[(round(np.hypot((q['ra']-ra)*np.cos(np.radians(de)),q['dec']-de)*3600,1),q['ID'],q.get('GAIAmag')) for q in d][:4])
        json.dump(T,open(F,'w'))
