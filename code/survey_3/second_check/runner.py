"""run a program over a list of stars (or line numbers) in two processes"""
import os, subprocess, sys, time, csv
C='/home/claude/skeptic/k2r/code/'; O='/home/claude/skeptic/k2r/out/'
def go(prog,items,tag,n=2,extra=()):
    env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONPATH=C, NUMBA_CACHE_DIR='/tmp/nbk2n', NUMBA_NUM_THREADS='1')
    items=[str(x) for x in items]; t=time.time()
    ps=[subprocess.Popen([sys.executable,'-u',C+prog]+list(extra)+items[i::n],stdout=open(O+f'{tag}{i}.log','w'),stderr=subprocess.STDOUT,env=env,cwd=C) for i in range(n) if items[i::n]]
    for p in ps: p.wait()
    s=''.join(open(O+f'{tag}{i}.log').read() for i in range(len(ps)))
    return s+'\n[%s took %.0f s]'%(tag,time.time()-t)
def stars():
    E=[]
    for r in csv.DictReader(open('/home/claude/skeptic/k2r/list.csv')):
        if r['epic'] not in E: E.append(r['epic'])
    return E
def lines(): return [r['no'] for r in csv.DictReader(open('/home/claude/skeptic/k2r/list.csv'))]
