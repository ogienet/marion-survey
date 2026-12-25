"""a few dozen comparison stars per campaign: K2SFF default-aperture curves as small text files; stars picked at random from the public bucket listing (large image files = bright stars)"""
import requests, re, random, os, time, sys
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/k2w/'; S=requests.Session(); random.seed(7)
def ls(prefix,delim=True,mx=1000):
    r=S.get('https://stpubdata.s3.amazonaws.com/',params={'list-type':'2','prefix':prefix,'max-keys':str(mx),**({'delimiter':'/'} if delim else {})},timeout=60); r.raise_for_status(); t=r.text
    return re.findall(r'<Prefix>([^<]+)</Prefix>',t)[1:] if delim else [(a,int(b)) for a,b in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',t)]
def get(j):
    e,c=j; s=f'{e:09d}'; cc=f'c{c:02d}'; out=f'{B}data/cmp/{e}-c{c:02d}.txt'
    if os.path.exists(out): return 1
    u=f'https://archive.stsci.edu/hlsps/k2sff/{cc}/{s[:4]}00000/{s[4:]}/hlsp_k2sff_k2_lightcurve_{s}-{cc}_kepler_v1_llc-default-aper.txt'
    try:
        r=S.get(u,timeout=60)
        if r.status_code==200 and len(r.content)>20000: open(out,'wb').write(r.content); return 1
        return f'{r.status_code} {len(r.content)}'
    except Exception as ex: return str(ex)[:80]
for c in [int(x) for x in sys.argv[1:]] or (5,16,18,6,17,2,15):
    T=time.time(); base=f'k2/public/target_pixel_files/c{c}/'; a=[p for p in ls(base) if re.search(r'/2[0-9]{8}/$',p) and not p.endswith('/200000000/')]; picks=[]; k=0
    random.shuffle(a)
    subs=[]
    for p in a[:14]:
        x=ls(p); subs+=[(p,q) for q in random.sample(x,min(4,len(x)))]
    def one(pq):
        ks=[(k_,sz) for k_,sz in ls(pq[1],False) if 'lpd-targ' in k_]; ks.sort(key=lambda z:-z[1]); ks=ks[:max(3,len(ks)//4)]; ks=random.sample(ks,min(2,len(ks))); return [int(re.search(r'ktwo(\d{9})',k_).group(1)) for k_,_ in ks]
    with ThreadPoolExecutor(4) as ex: picks=[(e,c) for v in ex.map(one,subs) for e in v]
    random.shuffle(picks); picks=picks[:90]
    with ThreadPoolExecutor(5) as ex: r=list(ex.map(get,picks))
    print(c,len(a),'folders',len(picks),'picked',sum(x==1 for x in r),'curves',[x for x in r if x!=1][:3],f'{time.time()-T:.0f}s',flush=True)
