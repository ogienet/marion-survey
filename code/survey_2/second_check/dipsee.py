"""single dips from the pickles of place2 beside K2SFF"""
import pickle,sys,numpy as np
B='/home/claude/skeptic/k2e/out/'
for n in sys.argv[1:]:
    a=pickle.load(open(f'{B}pl2_{n}.pkl','rb')); s=pickle.load(open(f'{B}sig{n}.pkl','rb')); F={(x[0],x[1]):x for x in s['evf']}
    print('#'+n,' '.join(f"{t:.1f}:{x*1e6:.0f}+-{e*1e6:.0f}"+(f"/{F[(c,k)][3]*1e6:.0f}" if (c,k) in F else '/-') for c,k,t,x,e,f in a['ev']))
