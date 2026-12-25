import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import post,pandas as pd,numpy as np
I,q=post.load('real'); n=len(I); s=I.snr15.values
for a in range(0,n,500): print(a,np.percentile(s[a:a+500],[10,50,90]).round(1), 'below 9:',(s[a:a+500]<9).mean().round(2))
