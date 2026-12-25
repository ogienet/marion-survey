"""both lists: which star-campaign files are needed, which of them I already have from the earlier rounds"""
import pandas as pd, os, shutil
B='/home/claude/skeptic/k2r/'; O=['/home/claude/skeptic/k2o/data/','/home/claude/skeptic/k2e/data/']
a=pd.read_csv(B+'list.csv'); b=pd.read_csv(B+'list_two.csv'); need={}
for r in pd.concat([a[['epic','campaigns']],b[['epic','campaigns']]]).itertuples():
    for c in str(r.campaigns).split('/'): need.setdefault((int(r.epic),int(c)),0)
print(len(need),'star-campaigns,',len({e for e,c in need}),'stars'); have=0
for (e,c) in need:
    for d in O:
        for s,x in (('tpf','.fits.gz'),('sff','.fits')):
            f=f'{d}{s}/{e}-c{c:02d}{x}'; g=f'{B}data/{s}/{e}-c{c:02d}{x}'
            if os.path.exists(f) and not os.path.exists(g): os.symlink(f,g); have+=1
        f=f'{d}gaia/{e}.csv'; g=f'{B}data/gaia/{e}.csv'
        if os.path.exists(f) and not os.path.exists(g): os.symlink(f,g)
print('already there:',have,'files'); pd.DataFrame([dict(no=i,epic=e,campaigns=c) for i,(e,c) in enumerate(need)]).to_csv(B+'out/need.csv',index=False)
from collections import Counter
print(Counter(c for e,c in need))
