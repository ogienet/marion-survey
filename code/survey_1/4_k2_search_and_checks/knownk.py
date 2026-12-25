# compare signals with every catalogue at hand (position based, so EPIC/KIC/TIC naming does not matter)
import numpy as np,pandas as pd
W='/home/claude/marion/k2/data/'
def table():
    r=[]
    d=pd.read_parquet(W+'k2pandc.parquet'); 
    for x in d.itertuples(): r.append((x.ra,x.dec,x.pl_orbper,x.pl_tranmid,x.pl_rade,str(x.pl_name) if str(x.pl_name)!='nan' else str(x.epic_candname),'k2pandc:'+str(x.disposition)))
    d=pd.read_parquet(W+'cumulative.parquet')
    for x in d.itertuples(): r.append((x.ra,x.dec,x.koi_period,x.koi_time0bk+2454833 if 'koi_time0bk' in d else np.nan,x.koi_prad,str(x.kepoi_name),'koi:'+str(x.koi_disposition)))
    d=pd.read_parquet(W+'ps.parquet')
    for x in d.itertuples(): r.append((x.ra,x.dec,x.pl_orbper,x.pl_tranmid,x.pl_rade,x.pl_name,'ps'))
    d=pd.read_parquet(W+'toi.parquet')
    for x in d.itertuples(): r.append((x.ra,x.dec,x.pl_orbper,x.pl_tranmid,x.pl_rade,'TOI-'+str(x.toi),'toi:'+str(x.tfopwg_disp)))
    k=pd.DataFrame(r,columns=['ra','dec','P','T0','Rp','name','src']); return k
def compare(sig,ra,dec,k=None,rad=20.):
    """sig: list of periods for one star. returns text of the matches, best period relation"""
    k=table() if k is None else k; d=np.hypot((k.ra-ra)*np.cos(np.radians(dec)),k.dec-dec)*3600; q=k[d<rad]; return q.assign(sep=d[d<rad])
def harm(P,Q,tol=0.004):
    for a,b in((1,1),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2),(1,4),(4,1),(3,4),(4,3)):
        if abs(P/(Q*a/b)-1)<tol: return f'{a}:{b}'
    return ''
EXTRA={248731669:[2.62415,21.9459],247455141:[3.0749],247335183:[8.39336],248780202:[3.04829]}   # skydex.org entry k2-m-dwarf-transit-candidates-5, 11 Dec 2026
