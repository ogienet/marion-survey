# Gaia DR4 neighbours (40") of candidate stars, cached in out/nb/
import sys,os,concurrent.futures as cf; sys.path.insert(0,'/home/claude/marion/k2t/code'); import gaiavet,post,pandas as pd,numpy as np
O=post.O+'nb/'; os.makedirs(O,exist_ok=True)
def get(e,ra,dec):
    f=O+f'{e}.csv'
    if not os.path.exists(f):
        r=gaiavet.neighbours(ra,dec)
        if r is None: return e,None
        r.to_csv(f,index=False)
    return e,pd.read_csv(f)
def summary(e,x,depth,r):
    """x: sample row; which neighbours could make the dip if they were eclipsed completely?"""
    t=r[r.source_id==x.source_id]; dt=(2016.5-r.ref_epoch); ra=r.ra+r.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(r.dec)); de=r.dec+r.pmdec.fillna(0)*dt/3.6e6
    a0,d0=(x.ra+np.nan_to_num(x.pmra)*(2016.5-x.ref_epoch)/3.6e6/np.cos(np.radians(x.dec)),x.dec+np.nan_to_num(x.pmdec)*(2016.5-x.ref_epoch)/3.6e6); dx=(ra-a0)*np.cos(np.radians(d0))*3600; dy=(de-d0)*3600; sep=np.hypot(dx,dy); o=r.assign(dx=dx,dy=dy,sep=sep,dG=r.phot_g_mean_mag-x.G)[r.source_id!=x.source_id].sort_values('sep'); lim=-2.5*np.log10(max(depth,1e-6)); can=o[(o.dG<lim+0.3)&(o.sep<20)]
    s=f"{e}: RUWE {t.ruwe.iloc[0] if len(t) else np.nan:.2f}, multi-peak {t.ipd_frac_multi_peak.iloc[0] if len(t) else -1}%, var {t.phot_variable_flag.iloc[0] if len(t) else ''} {t.phot_variable_best_class.iloc[0] if len(t) else ''}, RV err {t.radial_velocity_error.iloc[0] if len(t) else np.nan} ({t.rv_nb_transits.iloc[0] if len(t) else 0}); magnitude limit for a culprit dG<{lim:.1f}; "
    return s+('; '.join(f"{c.sep:.1f}\" dG {c.dG:+.1f}" for c in can.itertuples()) or 'NO neighbour within 20" can do it'),can
if __name__=='__main__':
    import cand; s,I,q=cand.table('real',float(sys.argv[2]) if len(sys.argv)>2 else 6.5); x=q[q.pass1&(q.known=='')].sort_values('sc',ascending=False).drop_duplicates('epic').head(int(sys.argv[1]))
    with cf.ThreadPoolExecutor(4) as ex: R=dict(ex.map(lambda e:get(e,float(s.ra[e]),float(s.dec[e])),x.epic))
    for y in x.itertuples():
        if R[y.epic] is None: print(y.epic,'query failed'); continue
        print(summary(y.epic,s.loc[y.epic],y.depth,R[y.epic])[0],flush=True)
