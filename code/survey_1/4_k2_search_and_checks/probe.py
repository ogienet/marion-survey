import requests,re
s=requests.Session()
def ls(p):
    r=s.get('https://stpubdata.s3.amazonaws.com/',params={'list-type':'2','delimiter':'/','prefix':p,'max-keys':'1000'},timeout=60).text
    pf=re.findall(r'<Prefix>([^<]+)</Prefix>',r)[1:]; k=re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',r)
    return pf,k
for p in ['mast/hlsp/','k2/public/','kepler/public/','k2/public/lightcurves/','k2/public/lightcurves/c0/','kepler/public/lightcurves/']:
    a,b=ls(p); print(p,len(a),a[:30],b[:5])
def web(u):
    r=s.get(u,timeout=60); h=re.findall(r'href="([^"]+)"',r.text); print(u,r.status_code,len(h),h[:40]); return h
web('https://archive.stsci.edu/hlsps/everest/v2/')
web('https://archive.stsci.edu/hlsps/everest/v2/bundles/')
web('https://archive.stsci.edu/hlsps/k2sff/')
