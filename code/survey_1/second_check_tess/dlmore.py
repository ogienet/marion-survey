# all remaining sectors that hold predicted dips for the given stars: python dlmore.py tic[:max] ...
import sys; args=sys.argv[1:]; sys.argv=[sys.argv[0]]
from select_download import *
PK=json.load(open(B+'picks_all.json')) if os.path.exists(B+'picks_all.json') else {}
jobs=[]
for a in args:
    tic,_,m=a.partition(':'); tic=int(tic); p=choose(tic,int(m or 60)); PK[str(tic)]=p; r=L[L.tic==tic].iloc[0]; jobs+=[(tic,s,r.ra_2016,r.dec_2016) for s in p]
json.dump(PK,open(B+'picks_all.json','w')); jobs=[j for j in jobs if not os.path.exists(B+'cut/%d_s%04d.npz'%(j[0],j[1]))]; print(len(jobs),'to get',flush=True); t0=time.time()
with ThreadPoolExecutor(10) as ex: res=list(ex.map(fetch,jobs))
print([os.path.basename(f)+' '+m for f,m in res if m not in ('ok','have')],round(time.time()-t0),'s'); print({k:len(v) for k,v in PK.items()})
