# photometry centred on a neighbour star instead of the target: does the dip belong to the neighbour?
import sys,numpy as np,pandas as pd,pickle; sys.path.insert(0,'/home/claude/marion/k2/code'); import vetpix as V,nb,gaiavet
def run(e,camps,ephs,sepmax=16.,which=None):
    S=pd.read_parquet(V.W+'data/sample_k2.parquet').set_index('epic'); x=S.loc[e]; n=nb.get(e,float(x.ra),float(x.dec))[1]; t,c=nb.summary(e,x,1e-4,n); n['sep']=np.hypot((n.ra-x.ra)*np.cos(np.radians(x.dec)),n.dec-x.dec)*3600; n=n[(n.source_id!=x.source_id)&(n.sep<sepmax)].sort_values('phot_g_mean_mag')
    for q in n.head(which or 2).itertuples():
        print(f"neighbour {q.source_id} at {q.sep:.1f} arcsec, G {q.phot_g_mean_mag:.2f}, BP-RP {q.phot_bp_mean_mag-q.phot_rp_mean_mag:.2f}, parallax {q.parallax:.2f}+-{q.parallax_error:.2f}, M_G {q.phot_g_mean_mag+5*np.log10(max(q.parallax,1e-3)/100):.1f}, Teff {q.teff}, RUWE {q.ruwe:.2f}, RA {q.ra:.5f} Dec {q.dec:.5f}",flush=True); y=x.copy(); y['ra'],y['dec'],y['pmra'],y['pmdec'],y['ref_epoch']=q.ra,q.dec,np.nan_to_num(q.pmra),np.nan_to_num(q.pmdec),q.ref_epoch
        for c in camps:
            o=V.own(e,c,y,ephs,(),('all','small'))
            if o is None: print('   C',c,'not in the stamp'); continue
            for k in range(len(ephs)): R=V.meas(o,k); print(f"   C{c} P {ephs[k][0]:.4f} on the neighbour: "+' '.join(f"{a} {v['depth']*1e6:.0f}+-{v['e']*1e6:.0f} ({v['depth']/v['e']:.1f})" for a,v in R.items() if v),flush=True)
if __name__=='__main__': run(212035441,(5,16,18),[(2.71454,2308.5719,0.0579),(6.91345,2311.096,0.0457)],which=1)
