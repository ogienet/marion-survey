# stars that joined the sample after their campaign was processed: fetch and clean them into a small side folder c###p
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import fetch,cleanall
W='/home/claude/marion/k2/data/'; s=pd.read_parquet(W+'sample_camp.parquet')
for c in sorted(s.camp.unique()):
    d=W+f'cl/c{c:03d}/'
    if not os.path.exists(d+'done') or os.path.exists(W+f'cl/c{c:03d}p/done'): continue
    have=set(np.load(d+'epic.npy').tolist()); new=[int(e) for e in s[s.camp==c].epic if int(e) not in have]
    if not new: continue
    main=W+f'lc/c{c:03d}.npz'; assert not os.path.exists(main); fetch.run(int(c),new)
    if not os.path.exists(main): continue
    os.rename(W+f'cl/c{c:03d}',W+f'cl/c{c:03d}_keep'); 
    try: cleanall.run(int(c)); os.rename(W+f'cl/c{c:03d}',W+f'cl/c{c:03d}p')
    finally: os.rename(W+f'cl/c{c:03d}_keep',W+f'cl/c{c:03d}'); os.remove(main)
print('PATCHED',flush=True)
