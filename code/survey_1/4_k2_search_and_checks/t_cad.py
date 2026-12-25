import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K,pandas as pd,numpy as np
c=pd.read_parquet('/home/claude/marion/k2/data/sample_camp.parquet')
for camp in(102,111,112,91,0):
    ids=c[c.camp==camp].epic.values[:4]
    for e in ids:
        a,_,_=K.everest(e,camp) if camp not in(91,) else (None,0,0); b,_,_=K.k2sff(e,camp); print(camp,e,'EV',None if a is None else (len(a),a['CADN'].min(),a['CADN'].max(),np.nanmin(np.where(a['TIME']>0,a['TIME'],np.nan)),np.nanmax(a['TIME'])),'SF',None if b is None else (len(b),b['CADENCENO'].min(),b['CADENCENO'].max(),b['T'].min(),b['T'].max()))
