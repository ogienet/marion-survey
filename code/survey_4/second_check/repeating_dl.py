"""download raw K2 target pixel files (public STScI bucket), K2SFF and EVEREST curves for my list, star by star"""
import os, sys, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/k2v/'
L=pd.read_csv(B+'list.csv',dtype=str); S=requests.Session(); jobs=[]
for _,r in L.iterrows():
    for c in str(r.campaigns).split('/'):
        if (int(r.epic),int(c)) not in jobs: jobs.append((int(r.epic),int(c)))
def get(url,out,mn=10000):
    if os.path.exists(out) and os.path.getsize(out)>mn: return 'have'
    st=''
    for k in range(4):
        try:
            r=S.get(url,timeout=180)
            if r.status_code==200 and len(r.content)>mn:
                open(out+'.part','wb').write(r.content); os.replace(out+'.part',out); return f'ok {len(r.content)}'
            st=f'http {r.status_code} len {len(r.content)} {r.text[:60]!r}'
            if r.status_code in (404,403): return st
        except Exception as ex: st=f'err {type(ex).__name__} {str(ex)[:100]}'
        time.sleep(2+3*k)
    return st
def job(j):
    kind,e,c,u,out=j; st=get(u,out)
    print(time.strftime('%H:%M:%S'),kind,e,c,st,flush=True)
todo=[]
for e,c in jobs:
    s=f'{e:09d}'; cc=f'c{c:02d}'
    todo.append(('tpf',e,c,f'https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c{c}/{s[:4]}00000/{s[4:6]}000/ktwo{s}-{cc}_lpd-targ.fits.gz',f'{B}data/tpf/{e}-c{c:02d}.fits.gz'))
    todo.append(('sff',e,c,f'https://archive.stsci.edu/hlsps/k2sff/{cc}/{s[:4]}00000/{s[4:]}/hlsp_k2sff_k2_lightcurve_{s}-{cc}_kepler_v1_llc.fits',f'{B}data/sff/{e}-c{c:02d}.fits'))
    todo.append(('eve',e,c,f'https://archive.stsci.edu/hlsps/everest/v2/{cc}/{s[:4]}00000/{s[4:]}/hlsp_everest_k2_llc_{s}-{cc}_kepler_v2.0_lc.fits',f'{B}data/eve/{e}-c{c:02d}.fits'))
print(len(todo),'files',flush=True)
with ThreadPoolExecutor(5) as ex: list(ex.map(job,todo))
print('done',time.strftime('%H:%M:%S'),flush=True)
