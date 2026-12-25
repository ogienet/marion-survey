import sys,time; sys.path.insert(0,'/home/claude/marion/k2/pkg'); import run_k2 as R,k2search as K,numpy as np
t0=time.time(); D=R.Data('/home/claude/marion/k2/tdata',True,False); print('read',round(time.time()-t0,1),'s; stars',len(D.at),'multi',sum(len(v)>1 for v in D.at.values()))
import resource; print('memory MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
for e in (211924657,211414619,211579112):
    if e not in D.at: continue
    c0=time.process_time(); r=R.work((D,e,'real',1)); print(e,[x[0] for x in D.at[e]],'cpu',round(time.process_time()-c0,2),[(round(x['P'],5),round(x['S'],1),x['ntr'],x.get('per')) for x in r['sig'][:4]],r.get('err'))
m=[e for e,v in D.at.items() if len(v)>1]; rng=np.random.default_rng(0); c0=time.process_time(); 
for e in rng.choice(m,12,replace=False): R.work((D,int(e),'real',1))
print('mean cpu of 12 random multi-campaign stars',round((time.process_time()-c0)/12,2))
