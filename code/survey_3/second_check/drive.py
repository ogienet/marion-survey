"""usage: drive.py prog tag [epics...]: runs a program over stars in two processes; the list is taken from K2LIST (default list.csv)"""
import sys, os, subprocess, time, pandas as pd
B='/home/claude/skeptic/k2r/'; prog,tag=sys.argv[1:3]; want=sys.argv[3:]
if not want:
    L=pd.read_csv(B+os.environ.get('K2LIST','list.csv')); done=set(open(B+f'out/done_{tag}.txt').read().split()) if os.path.exists(B+f'out/done_{tag}.txt') else set(); want=[str(k) for k in L.epic.unique() if str(k) not in done]
q=list(want); ps={}; t=time.time()
while q or ps:
    for k in list(ps):
        if ps[k][0].poll() is not None: open(B+f'out/done_{tag}.txt','a').write(ps[k][1]+'\n'); del ps[k]
    while q and len(ps)<2:
        e=q.pop(0); k=[i for i in (0,1) if i not in ps][0]; ps[k]=(subprocess.Popen([sys.executable,'-W','ignore','-u',B+'code/'+prog,e],stdout=open(B+f'out/{tag}_{e}.log','w'),stderr=subprocess.STDOUT,cwd=B+'code'),e)
    time.sleep(0.2)
print('done',len(want),'stars',round(time.time()-t))
