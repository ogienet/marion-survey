import sys,time; sys.path.insert(0,'/home/claude/marion/k2/code'); import srun,pandas as pd,numpy as np
s=pd.read_parquet(srun.W+'sample_k2.parquet').set_index('epic'); T0_=0; T={205913009:[3],249619926:[15],204414551:[15],246199087:[12],211414619:[16],246131201:[12],220322258:[8],201912552:[1],206209135:[3],249631677:[15],210693462:[4]}; st=srun.Store(sorted({c for v in T.values() for c in v}))
for e,c in T.items():
    if e not in s.index: print(e,'not in sample'); continue
    t0=time.process_time(); i,r=srun.star(st,e,c,float(s.R[e]),float(s.M[e])); print(e,'cpu',round(time.process_time()-t0,2),'junk',i.get('junk'),'|',' '.join(f"{x['kind'][0]}{x['P']:.4f}:S{x['S']:.1f}/sc{x['sc']:.1f}/n{x['ntr']}/chf{x['chf']:.1f}/S3 {x['S3']:.1f}/up{x['Sup']:.1f}/o{x.get('oS',np.nan):.1f}" for x in r))
