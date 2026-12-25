# ephemeris matches of a candidate among published K2 lists AND Gaia DR4 / VSX eclipsing binaries around the star
import sys,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/known'); sys.path.insert(0,'/home/claude/marion/k2/code'); import gaiavet
W='/home/claude/marion/k2/'
def run(e,Ps,rad=1200.):
    S=pd.read_parquet(W+'data/sample_k2.parquet').set_index('epic'); x=S.loc[e]; r=gaiavet.ebs(float(x.ra),float(x.dec),rad)
    if r is None: print(e,'Gaia query failed'); return
    if not len(r): print(e,f'no Gaia DR4 eclipsing binary within {rad/60:.0f} arcmin'); return
    c='frequency' if 'frequency' in r else [k for k in r.columns if 'freq' in k][0]; r['P']=1/pd.to_numeric(r[c]); r['sep']=np.hypot((r.ra-x.ra)*np.cos(np.radians(x.dec)),r.dec-x.dec)*3600; r=r.sort_values('sep'); print(e,f"{len(r)} Gaia DR4 eclipsing binaries within {rad/60:.0f} arcmin; nearest: "+'; '.join(f"{q.sep:.0f} arcsec G {q.phot_g_mean_mag:.1f} P {q.P:.4f}" for q in r.head(4).itertuples()))
    for P in Ps:
        h=[(q.sep,q.phot_g_mean_mag,q.P,n) for q in r.itertuples() for n,f in(('1:1',1.),('1:2',.5),('2:1',2.),('1:3',1/3.),('3:1',3.)) if abs(q.P/(P*f)-1)<3e-3]; print(f'   same clock as {P:.4f}: ',h or 'none')
if __name__=='__main__':
    G=pd.read_pickle(W+'out/grp_sig.pkl'); L=[l.split() for l in open(W+'data/groups.txt') if l.strip()]
    for a in sys.argv[1:]: run(int(a),[float(l[2]) for l in L if l[1]==a])
