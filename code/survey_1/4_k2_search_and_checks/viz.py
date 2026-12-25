# whole published K2 tables from VizieR (Harvard mirror), one file per catalogue
import sys,os,time,urllib.request,urllib.parse; from concurrent.futures import ThreadPoolExecutor
D='/home/claude/marion/k2/lit/'; B='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
def get(cat,extra='-out.all&-out.max=unlimited&-out.add=_RAJ2000,_DEJ2000',name=None):
    f=D+(name or cat.replace('/','_').replace('+','p'))+'.tsv'
    if os.path.exists(f) and os.path.getsize(f)>0: return cat,os.path.getsize(f),'had'
    u=B+'-source='+urllib.parse.quote(cat,safe='/+')+'&'+extra
    for k in range(4):
        try:
            b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=240).read(); open(f,'wb').write(b); n=sum(1 for l in b.split(b'\n') if l and not l.startswith(b'#')); return cat,len(b),n
        except Exception as e: err=repr(e)[:90]; time.sleep(5*(k+1))
    return cat,0,err
if __name__=='__main__':
    with ThreadPoolExecutor(4) as p:
        for r in p.map(get,sys.argv[1:]): print(*r,flush=True)
