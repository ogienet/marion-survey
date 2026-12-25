import json,os,numpy as np,pandas as pd
B='/home/claude/skeptic/tess/'; n=0; g4=0; g35=0; mx=[]; tot=0
for no in range(1,int(__import__("sys").argv[1]) if len(__import__("sys").argv)>1 else 80):
    f=[x for x in (B+'logs/L%02d_deep.json'%no,B+'logs/L%02d.json'%no) if os.path.exists(x)]
    if not f: continue
    o=json.load(open(f[0]))
    if not o.get('n'): continue
    n+=o['n_other']; g4+=o['n_other_ge4']; mx.append((o['deepest_other_sigma'],no,o['n_other'])); tot+=1
mx=sorted(mx,reverse=True); print('lines',tot,'other clocks (each with +-0.03 d freedom):',n,'of which >=4 sigma:',g4,'; lines whose deepest other clock reaches 4 sigma:',sum(m[0]>=4 for m in mx),'; median of the deepest: %.1f'%np.median([m[0] for m in mx]),'; top:',[(round(a,1),b,c) for a,b,c in mx[:6]])
