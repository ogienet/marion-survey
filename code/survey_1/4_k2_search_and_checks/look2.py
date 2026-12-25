import pandas as pd,numpy as np
g=pd.read_pickle('/home/claude/marion/mdwarfs.pkl'); print(type(g)); print(g.shape); print(g.dtypes.to_string()); print(g.head(3).T.to_string())
for c in ['Tmag','phot_g_mean_mag','G','dec','parallax','R','rad']:
    if c in g: print(c, g[c].describe().to_string())
