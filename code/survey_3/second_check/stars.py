import pandas as pd, numpy as np, pickle, os, sys
from astropy.io import fits
B='/home/claude/skeptic/k2r/'; L=pd.concat([pd.read_csv(B+'list.csv'),pd.read_csv(B+'list_extra.csv'),pd.read_csv(B+'list_extra2.csv')],ignore_index=True)
# rough dwarf main sequence (Pecaut & Mamajek style, from memory): M_G, mass, radius (Sun=1)
MG=np.array([5.5,6.4,7.2,7.9,8.4,8.9,9.5,10.2,11.0,11.8,12.7,13.9,15.0]); MS=np.array([.88,.78,.70,.62,.57,.52,.45,.38,.30,.23,.17,.12,.09]); RS=np.array([.83,.75,.67,.60,.56,.50,.44,.38,.31,.25,.20,.15,.12])
out=[]
for e in L.epic.unique():
    g=pd.read_csv(f'{B}data/gaia/{e}.csv'); f=[x for x in os.listdir(B+'data/tpf') if x.startswith(str(e))][0]; p=fits.getheader(B+'data/tpf/'+f,0)
    d=np.hypot((g.ra-p['RA_OBJ'])*np.cos(np.radians(p['DEC_OBJ'])),g.dec-p['DEC_OBJ'])*3600
    c=g[d<6]; i=(d[d<6]/3+np.abs(c.phot_g_mean_mag-p['KEPMAG'])).idxmin(); s=g.loc[i]; sep=np.hypot((g.ra-s.ra)*np.cos(np.radians(s.dec)),g.dec-s.dec)*3600
    mg=s.phot_g_mean_mag+5*np.log10(s.parallax/100) if s.parallax>0 else 11.0; m=np.interp(mg,MG,MS); r=np.interp(mg,MG,RS); rho=m/r**3
    nb=[(round(float(sep[k]),1),round(float(g.phot_g_mean_mag[k]-s.phot_g_mean_mag),1)) for k in g.index if k!=i and sep[k]<22 and g.phot_g_mean_mag[k]-s.phot_g_mean_mag<7]
    nb.sort(); print(e,'G %.2f BP-RP %.2f plx %.2f+-%.2f d %.0fpc M_G %.2f -> M %.2f R %.2f rho %.1f RUWE %.2f multipk %s var %s | nb<22": %s'%(s.phot_g_mean_mag,s.phot_bp_mean_mag-s.phot_rp_mean_mag,s.parallax,s.parallax_error,1000/s.parallax if s.parallax>0 else -1,mg,m,r,rho,s.ruwe,s.ipd_frac_multi_peak,s.phot_variable_flag,nb[:8]))
    for x in L[L.epic==e].itertuples():
        q=pickle.load(open(f'{B}out/sig{x.no:02d}.pkl','rb')); dep=q['own']['depth']; rp=np.sqrt(max(dep,0))*r*109.1; tmax=24*x.period_d/np.pi*np.arcsin(min(1,(1+np.sqrt(max(dep,0)))/(4.2084*(m*x.period_d**2)**(1/3)/r)))
        print(f'      #{x.no} P={x.period_d} depth {dep*1e6:.0f} -> Rp {rp:.1f} Re ; max duration (circular, central) {tmax:.1f} h, claimed {x.dur_h}')
    out.append(dict(epic=e,G=s.phot_g_mean_mag,bprp=s.phot_bp_mean_mag-s.phot_rp_mean_mag,plx=s.parallax,MG=mg,M=m,R=r,ruwe=s.ruwe,nb=str(nb)))
pd.DataFrame(out).to_csv(B+'out/stars.csv',index=False)
