# watches the vetting table and makes the final files of every signal that passes, one star after the other, until told to stop
import sys,os,time,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import finish,vetall as VA
W=VA.W; Q=VA.load(W+'out/all.pkl'); skip={int(a) for a in sys.argv[1:]}; idle=0
while idle<60 and not os.path.exists(W+'out/STOPFIN'):
    d=pd.read_csv(W+'out/vet_auto2.csv'); d=d[(d.own_S>=5)&((d.fake>=.01)|d.fake.isna())&(d.oe<3.2)]; todo=[int(e) for e in dict.fromkeys(d.epic) if int(e) not in skip]
    if not todo: idle+=1; time.sleep(20); continue
    idle=0; e=todo[0]; skip.add(e)
    try: finish.go(e,Q,only=[float(p) for p in d[d.epic==e].P])
    except Exception as z: print(e,type(z).__name__,z,flush=True)
print('LOOPDONE',flush=True)
