import requests,re,time
s=requests.Session()
def web(u):
    r=s.get(u,timeout=60); return re.findall(r'<a href="([^"]+)">[^<]*</a>\s*(?:</td><td[^>]*>)?\s*([^<\n]*)',r.text), r.text
for u in ['https://archive.stsci.edu/hlsps/everest/v2/c05/211300000/01344/','https://archive.stsci.edu/hlsps/k2sff/c05/211300000/01344/','https://archive.stsci.edu/hlsps/everest/v2/bundles/c05/211300000/']:
    h,t=web(u); print(u); print(t[:1800])
for u in ['https://archive.stsci.edu/hlsps/everest/v2/c05/211300000/01344/hlsp_everest_k2_llc_211301344-c05_kepler_v2.0_lc.fits','https://archive.stsci.edu/hlsps/k2sff/c05/211300000/01344/hlsp_k2sff_k2_lightcurve_211301344-c05_kepler_v1_llc.fits','https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/c5/211300000/01000/ktwo211301344-c05_llc.fits']:
    t0=time.time(); r=s.get(u,timeout=60); print(u,r.status_code,len(r.content),round(time.time()-t0,2))
