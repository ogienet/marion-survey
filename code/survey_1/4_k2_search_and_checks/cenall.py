# centroid localisation of every signal of a star in every campaign, turned into east/north on the sky and combined
import sys,os,pickle,time,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,cen,loc,phot
O=V.W+'out/cen/'; os.makedirs(O,exist_ok=True)
def cd(h): c1,c2=float(h['1CDLT4']),float(h['2CDLT4']); return np.array([[c1*float(h['11PC4']),c1*float(h['12PC4'])],[c2*float(h['21PC4']),c2*float(h['22PC4'])]])*3600
def one(e,c,x,ephs):
    f=O+f'{e}_{c}.pkl'
    if os.path.exists(f): return pickle.load(open(f,'rb'))
    p=cen.prep(e,c,x)
    if p is None: return None
    o=dict(epic=e,camp=c,t=p['t'],ephs=ephs,A=cd(p['h1']),im=p['im'],cx=p['cx'],cy=p['cy'],px=p['px'],py=p['py'],r={})
    for rad in(3.0,2.05): o['r'][rad]=cen.run(p,ephs,rad)
    pickle.dump(o,open(f,'wb')); return o
def sky(e,k,camps,neigh=None,verbose=True):
    """east, north position (arcsec) of the dimming source from the star's own light centre, every campaign and all together"""
    Wt=np.zeros((2,2)); v=np.zeros(2); L=[]; chi=[]
    for c in camps:
        f=O+f'{e}_{c}.pkl'
        if not os.path.exists(f): continue
        o=pickle.load(open(f,'rb')); q=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); R=V.meas(q,k); eph=o['ephs'][k]; 
        if R['all'] is None: continue
        d,ed=R['all']['depth'],R['all']['e']; best=None
        for rad,r in o['r'].items():
            a=cen.shift(o['t'],r['x'][0],r['x'][1],eph); b=cen.shift(o['t'],r['y'][0],r['y'][1],eph)
            if not np.isfinite(a[1]+b[1]): continue
            s=np.array([-a[0]/d,-b[0]/d]); es=np.array([a[1]/d,b[1]/d]); 
            if best is None or np.hypot(*es)<np.hypot(*best[1]): best=(s,es,rad)
        if best is None: continue
        s,es,rad=best; A=o['A']; p=A@s; C=A@np.diag(es**2)@A.T; I=np.linalg.inv(C); Wt+=I; v+=I@p; L.append(f"C{c}: E {p[0]:+.1f}+-{np.sqrt(C[0,0]):.1f} N {p[1]:+.1f}+-{np.sqrt(C[1,1]):.1f}"); chi.append((p,I))
    if not L: return None
    C=np.linalg.inv(Wt); p=C@v; I=Wt; X=lambda u:sum(float((q-u)@J@(q-u)) for q,J in chi); 
    if verbose: print(f"{e} P {o['ephs'][k][0]:.4f} dimming source east {p[0]:+.2f}+-{np.sqrt(C[0,0]):.2f}, north {p[1]:+.2f}+-{np.sqrt(C[1,1]):.2f} arcsec; chi2 for the star itself {float(p@I@p):.1f} (2 dof) | "+'; '.join(L),flush=True)
    return dict(p=p,C=C,chi_star=float(p@I@p),chi_nb=[float((p-np.array(n))@I@(p-np.array(n))) for n in (neigh or [])])
if __name__=='__main__':
    S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic')
    for a in sys.argv[1:]:
        e=int(a); cs=sorted(int(f.split('_')[1][:-4]) for f in os.listdir(V.O) if f.startswith(f'{e}_')); E=None
        for c in cs:
            t0=time.time(); q=pickle.load(open(V.O+f'{e}_{c}.pkl','rb')); E=q['ephs']
            try: o=one(e,c,S.loc[e],E); print(e,c,'none' if o is None else f"noise x {1e3*1.4826*np.median(np.abs(o['r'][3.0]['x'][0][o['r'][3.0]['x'][1]])):.2f} / {1e3*1.4826*np.median(np.abs(o['r'][2.05]['x'][0][o['r'][2.05]['x'][1]])):.2f} mpx, {time.time()-t0:.0f} s",flush=True)
            except Exception as z: print(e,c,type(z).__name__,z,flush=True)
        for k in range(len(E)): sky(e,k,cs)
    print('CENDONE',flush=True)
