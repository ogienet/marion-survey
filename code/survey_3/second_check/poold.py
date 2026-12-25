from twod import *
from share2 import pool
for c in (8,111,112,16):
    p=pool(c); print(c,len(p),' '.join(f"{e}({q.scat*1e6:.0f})" for e,q in p),flush=True)
