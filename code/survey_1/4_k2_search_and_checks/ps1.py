# Pan-STARRS DR2 mean catalogue around a star (MAST): anything fainter than Gaia sees within 20 arcsec?
import sys,io,urllib.request,urllib.parse,numpy as np,pandas as pd
def cone(ra,dec,r=20.):
    q=dict(ra=f'{ra:.6f}',dec=f'{dec:.6f}',radius=f'{r/3600:.6f}',nDetections_gte='2',columns='[raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,iMeanKronMag]'); u='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?'+urllib.parse.urlencode(q)
    return pd.read_csv(io.StringIO(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=60).read().decode()))
if __name__=='__main__':
    S=pd.read_parquet('/home/claude/marion/k2/data/sample_k2.parquet').set_index('epic')
    for a in sys.argv[1:]:
        e=int(a); x=S.loc[e]; dt=2012.-x.ref_epoch; ra=x.ra+np.nan_to_num(x.pmra)*dt/3.6e6/np.cos(np.radians(x.dec)); de=x.dec+np.nan_to_num(x.pmdec)*dt/3.6e6
        try: d=cone(ra,de)
        except Exception as z: print(e,'failed:',repr(z)[:200]); break
        d['sep']=np.hypot((d.raMean-ra)*np.cos(np.radians(de)),d.decMean-de)*3600; d=d.replace(-999.,np.nan).sort_values('sep'); print(e,f'G {x.G:.2f}:','; '.join(f"{r.sep:.1f} as i {r.iMeanPSFMag:.1f} r {r.rMeanPSFMag:.1f} (n {r.nDetections})" for r in d.itertuples()) or 'nothing')
