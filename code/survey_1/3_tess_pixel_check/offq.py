# queue for the stricter test in NASA's light curves: reads offq.txt (tic;name,P,T0,dur;...) again and again, writes off/<tic>.loc
import os,sys,io,time,pickle,contextlib,offloc as L
idle=0
while idle<240:
    got=False
    for l in open('offq.txt'):
        f=[x for x in l.strip().split(';') if x]
        if len(f)<2: continue
        t=int(f[0]); o=f'off/{t}.loc'
        if os.path.exists(o) or os.path.exists(o+'k'): continue
        try: os.close(os.open(o+'k',os.O_CREAT|os.O_EXCL))
        except FileExistsError: continue
        got=True; sig=[(a[0],float(a[1]),float(a[2]),float(a[3])) for a in (x.split(',') for x in f[1:])]; b=io.StringIO(); t0=time.time()
        try:
            with contextlib.redirect_stdout(b): r,D=L.scan(t,sig)
            pickle.dump(r,open(f'off/{t}.locp','wb'))
        except Exception as e: b.write('failed '+repr(e)[:200]+'\n')
        s=f'TIC {t} ({time.time()-t0:.0f} s)\n'+b.getvalue(); open(o,'w').write(s); os.remove(o+'k'); print(s,flush=True); break
    if not got: idle+=1; time.sleep(15)
    else: idle=0
