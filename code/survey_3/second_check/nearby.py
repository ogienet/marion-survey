"""find other observed stars near a list star on the same detector channel: read only the first bytes of each file (header) from the archive"""
import requests,re,zlib,sys,json,numpy as np
from concurrent.futures import ThreadPoolExecutor
S=requests.Session(); A='https://archive.stsci.edu/missions/k2/target_pixel_files/'
def ls(u): t=S.get(u,timeout=60).text; return t
def folder(c,f4,f2): return sorted({int(x) for x in re.findall(r'ktwo(\d+)-c\d+_lpd',ls(f'{A}c{c}/{f4}00000/{f2}000/'))})
def subs(c,f4): return sorted(set(re.findall(r'href="[^"]*?(\d{2})000/?"',ls(f'{A}c{c}/{f4}00000/'))))
def head(e,c):
    s=f'{e:09d}'; u=f'{A}c{c}/{s[:4]}00000/{s[4:6]}000/ktwo{s}-c{c:02d}_lpd-targ.fits.gz'
    try:
        r=S.get(u,headers={'Range':'bytes=0-6000'},timeout=60); d=zlib.decompressobj(31).decompress(r.content); g=lambda k:(re.search((k.ljust(8)+r'=\s*([^/]+)').encode(),d) or [None,b''])[1].strip().decode(); n=r.headers.get('Content-Range','/0').split('/')[-1]
        return e,g('CHANNEL'),g('KEPMAG'),float(g('RA_OBJ')),float(g('DEC_OBJ')),int(n)
    except Exception as ex: return e,type(ex).__name__,'',np.nan,np.nan,0
if __name__=='__main__':
    c=int(sys.argv[1]); e0=int(sys.argv[2]); s=f'{e0:09d}'; h0=head(e0,c); print(h0); L=folder(c,s[:4],s[4:6])
    if len(L)<40:
        F=subs(c,s[:4]); print('folders',F); 
        for f in F: 
            if f!=s[4:6]: L+=folder(c,s[:4],f)
    L=sorted(set(L)-{e0},key=lambda a:abs(a-e0))[:int(sys.argv[3]) if len(sys.argv)>3 else 220]
    with ThreadPoolExecutor(6) as ex: H=list(ex.map(lambda a:head(a,c),L))
    H=[h for h in H if np.isfinite(h[3])]; d=lambda h:np.hypot((h[3]-h0[3])*np.cos(np.radians(h0[4])),h[4]-h0[4]); H.sort(key=d); print(len(H),'headers read')
    for h in H[:25]: print(h[0],'channel',h[1],'Kp',h[2],'distance %.2f deg'%d(h),'size %.1f MB'%(h[5]/1e6))
