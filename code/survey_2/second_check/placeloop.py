import subprocess,sys,os,time,csv,pickle
B='/home/claude/skeptic/k2e/'; skip={604,608,611,612,613,633,639}
env=dict(os.environ)
for r in csv.DictReader(open(B+'list.csv')):
    n=int(r['no'])
    if n in skip or os.path.exists(f'{B}out/prf{n}.pkl'): continue
    t=time.time()
    while not os.path.exists(f"{B}out/blind_{r['epic']}.json"):
        time.sleep(2)
        if time.time()-t>900: break
    subprocess.run([sys.executable,'-W','ignore','mkextra.py'],cwd=B+'code'); subprocess.run([sys.executable,'-W','ignore','-u','prf2.py',f'{n}:9:13'],cwd=B+'code',stdout=open(f'{B}out/prf_{n}.log','w'),stderr=subprocess.STDOUT)
print('place loop done',time.strftime('%H:%M:%S'))
