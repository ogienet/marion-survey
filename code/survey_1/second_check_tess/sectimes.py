import requests,re,json,datetime as dt
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/tess/'
S=requests.Session(); S.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=32))
def ls(p):
    r=S.get('https://stpubdata.s3.amazonaws.com/',params={'list-type':2,'prefix':p,'delimiter':'/'},timeout=60)
    return re.findall(r'<CommonPrefixes><Prefix>([^<]+)</Prefix>',r.text)
def one(s):
    out=[]
    for y in ls('tess/public/ffi/s%04d/'%s):
        for d in ls(y):
            m=re.search(r'/(\d{4})/(\d{3})/$',d)
            if m: out.append((dt.datetime(int(m[1]),1,1)+dt.timedelta(int(m[2])-1)).toordinal()+1721424.5-2457000)
    return s,(min(out),max(out)+1) if out else None
with ThreadPoolExecutor(24) as ex: R=dict(ex.map(one,range(1,116)))
json.dump(R,open(B+'sectimes.json','w'))
print({k:(v[0],round(v[1]-v[0])) for k,v in R.items() if v})
print('none:',[k for k,v in R.items() if not v])
