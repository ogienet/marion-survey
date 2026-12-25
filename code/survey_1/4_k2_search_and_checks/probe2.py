import requests,re
s=requests.Session()
def web(u,n=12):
    r=s.get(u,timeout=60); rows=re.findall(r'<a href="([^"]+)">[^<]*</a>(.*)',r.text); print(u,r.status_code,len(rows))
    for a,b in rows[:n]: print('   ',a,re.sub(r'<[^>]+>',' ',b).strip()[:80])
    return rows
web('https://archive.stsci.edu/hlsps/everest/v2/c05/',6)
web('https://archive.stsci.edu/hlsps/everest/v2/c05/211300000/',6)
web('https://archive.stsci.edu/hlsps/everest/v2/bundles/c05/',10)
web('https://archive.stsci.edu/hlsps/k2sff/c05/',6)
web('https://archive.stsci.edu/hlsps/k2sff/c05/211300000/',6)
web('https://archive.stsci.edu/hlsps/k2sff/download_scripts/',30)
print(s.get('https://archive.stsci.edu/hlsps/everest/v2/hlsp_everest_k2_llc_all_kepler_v2.0_readme.txt').text[:6000])
