import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lc as K, time, numpy as np
for e,c in [(201912552,1),(201367065,1),(206318379,3),(246199087,12)]:
    for nm,f in [('ev',K.everest),('sf',K.k2sff),('pd',K.pdc)]:
        t0=time.time(); a,h0,h1=f(e,c); 
        if a is None: print(e,c,nm,None); continue
        print(e,c,nm,len(a),a.dtype.names,round(time.time()-t0,2)); 
        if nm=='pd': print({k:h0.get(k) for k in ['KEPMAG','CHANNEL','RA_OBJ','DEC_OBJ','OBJECT']},{k:h1.get(k) for k in ['CROWDSAP','FLFRCSAP','NPIXSAP','CDPP3_0']})
        if nm=='ev': print({k:v for k,v in h1.items() if k[:2] not in('TT','TF','TU','TD')})
