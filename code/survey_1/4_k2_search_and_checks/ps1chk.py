# can a real Pan-STARRS source (4 or more detections) near a star be the origin of a dip? eclipse depth needed and distance from the measured centroid
import sys,os,pickle,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import ps1,fast as F,vetpix as V,blk
S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic')
def pos(e):
    fs=sorted(f for f in os.listdir(V.O) if f.startswith(f'{e}_')); os_=[pickle.load(open(V.O+f,'rb')) for f in fs]
    if all('res' in o and 'A' in o for o in os_): 
        n=len(os_[0]['res']); return [(os_[0]['ephs'][k][0],(lambda j:(j['all']['d'],j.get('pos')))(F.joint(os_,k,[o['camp'] for o in os_]))) for k in range(n)]
    cs=[int(f.split('_')[1][:-4]) for f in fs]; E=pickle.load(open(blk.O+f'{e}_{cs[0]}.pkl','rb'))['ephs']; out=[]
    for k in range(len(E)): b=blk.combine(e,k,cs,verbose=False); out.append((E[k][0],(b['d'],dict(p=b['p'],C=b['C']))))
    return out
def run(e,rad=20.,nmin=4):
    x=S.loc[e]; dt=2012.-x.ref_epoch; ra=x.ra+np.nan_to_num(x.pmra)*dt/3.6e6/np.cos(np.radians(x.dec)); de=x.dec+np.nan_to_num(x.pmdec)*dt/3.6e6; d=ps1.cone(ra,de,rad).replace(-999.,np.nan); d['dx']=(d.raMean-ra)*np.cos(np.radians(de))*3600; d['dy']=(d.decMean-de)*3600; d['sep']=np.hypot(d.dx,d.dy); t=d[d.sep<1.].sort_values('nDetections').iloc[-1]; q=d[(d.sep>=1.)&(d.nDetections>=nmin)].sort_values('sep'); P=pos(e); L=[]
    # move the source by the proper motion of the target between 2012 and the K2 epoch (about 2016.5)
    mx,my=np.nan_to_num(x.pmra)*4.5e-3,np.nan_to_num(x.pmdec)*4.5e-3
    for r in q.itertuples():
        dm=np.nanmin([r.rMeanPSFMag-t.rMeanPSFMag if np.isfinite(r.rMeanPSFMag) else np.nan,r.iMeanPSFMag-t.iMeanPSFMag if np.isfinite(r.iMeanPSFMag) else np.nan]); s=f"{r.sep:.1f} as (E {r.dx:+.1f} N {r.dy:+.1f}) i {r.iMeanPSFMag:.1f} r {r.rMeanPSFMag:.1f} n {r.nDetections}, {dm:.1f} mag fainter"
        for p,(dep,po) in P:
            need=dep*10**(.4*dm); z=''
            if po is not None: v=po['p']-np.array([r.dx-mx,r.dy-my]); z=f", centroid excludes it at {np.sqrt(v@np.linalg.solve(po['C'],v)):.1f} sigma"
            s+=f" | {p:.2f} d needs {need*100:.0f}%{z}"
        L.append(s)
    print(e,'\n    '.join(L) if L else f'no Pan-STARRS source with {nmin} or more detections within {rad:.0f} arcsec',flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        try: run(int(a))
        except Exception as z: print(a,type(z).__name__,str(z)[:160],flush=True)
