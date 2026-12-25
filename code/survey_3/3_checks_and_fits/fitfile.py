# final fits for the stars in a small file (one "epic:P1,P2" per line); two processes share the file by taking every second line
import sys,os; sys.path.insert(0,'/home/claude/marion/k2t/code'); import finish,vetall as VA
W=VA.W; Q=VA.load(W+'out/all.pkl'); L=[x.strip() for x in open(W+'data/fitlist.txt') if x.strip()]; i,n=int(sys.argv[1]),int(sys.argv[2])
for a in L[i::n]:
    e=int(a.split(':')[0]); P=[float(p) for p in a.split(':')[1].split(',')]
    if os.path.exists(W+f'out/top/{e}_folded.png'): continue
    try: finish.go(e,Q,only=P)
    except Exception as z: print(e,type(z).__name__,z,flush=True)
print('FITSDONE',flush=True)
