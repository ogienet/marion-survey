"""download only from the two allowed STScI hosts; both files of a star together, in list order, so that whole stars arrive one after the other"""
import os, sys, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/k2r/'
L=pd.read_csv(B+(sys.argv[1] if len(sys.argv)>1 else 'out/need.csv'),dtype=str); S=requests.Session(); jobs=[]
for _,r in L.iterrows():
    for c in str(r.campaigns).split('/'):
        if (int(r.epic),int(c)) not in jobs: jobs.append((int(r.epic),int(c)))
def get(url,out):
    if os.path.exists(out) and os.path.getsize(out)>10000: return 'have'
    st=''
    for k in range(4):
        try:
            r=S.get(url,timeout=180)
            if r.status_code==200 and len(r.content)>10000:
                open(out+'.part','wb').write(r.content); os.replace(out+'.part',out); return f'ok {len(r.content)}'
            st=f'http {r.status_code} len {len(r.content)}'
            if r.status_code in (404,403): return st
        except Exception as ex: st=f'err {type(ex).__name__} {str(ex)[:100]}'
        time.sleep(2+3*k)
    return st
def job(j):
    kind,e,c,us,out=j; st=''
    for u in us:
        st=get(u,out)
        if st.startswith('ok') or st=='have': break
    print(time.strftime('%H:%M:%S'),kind,e,c,st,flush=True)
todo=[]
for e,c in jobs:
    s=f'{e:09d}'; cc=f'c{c:02d}'
    todo.append(('tpf',e,c,[f'https://archive.stsci.edu/missions/k2/target_pixel_files/c{c}/{s[:4]}00000/{s[4:6]}000/ktwo{s}-{cc}_lpd-targ.fits.gz',
        f'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/url/missions/k2/target_pixel_files/c{c}/{s[:4]}00000/{s[4:6]}000/ktwo{s}-{cc}_lpd-targ.fits.gz'],f'{B}data/tpf/{e}-c{c:02d}.fits.gz'))
    todo.append(('sff',e,c,[f'https://archive.stsci.edu/hlsps/k2sff/{cc}/{s[:4]}00000/{s[4:]}/hlsp_k2sff_k2_lightcurve_{s}-{cc}_kepler_v1_llc.fits'],f'{B}data/sff/{e}-c{c:02d}.fits'))
print(len(todo),'files',flush=True)
with ThreadPoolExecutor(8) as ex: list(ex.map(job,todo))
print('done',time.strftime('%H:%M:%S'),flush=True)
