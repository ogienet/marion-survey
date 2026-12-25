import requests,io,pandas as pd,sys,time
T='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def q(s,timeout=900):
    for k in range(4):
        try:
            r=requests.get(T,params={'query':s,'format':'csv'},timeout=timeout)
            if r.status_code==200 and not r.text.startswith('ERROR'): return pd.read_csv(io.StringIO(r.text),low_memory=False)
            print(r.status_code,r.text[:300])
        except Exception as e: print(type(e).__name__,str(e)[:200])
        time.sleep(5)
c='epic_number,tm_name,k2_campaign_str,k2_lcflag,k2_scflag,k2_type,ra,dec,k2_plx,k2_dist,k2_pmra,k2_pmdec,k2_kepmag,k2_kepmagflag,k2_gmag,k2_rmag,k2_imag,k2_zmag,k2_jmag,k2_jmagerr,k2_hmag,k2_hmagerr,k2_kmag,k2_kmagerr,k2_w1mag,k2_w2mag,k2_teff,k2_logg,k2_rad,k2_mass,k2_spar_prov,k2_propid'
t0=time.time(); d=q(f'select {c} from k2targets'); print(d.shape,time.time()-t0); d.to_parquet('/home/claude/marion/k2/data/k2targets.parquet')
print(d.epic_number.nunique(), d.k2_campaign_str.value_counts().head(30).to_string())
c='kepid,tm_designation,teff,logg,mass,radius,kepmag,nkoi,ntce,ra,dec,st_quarters,jmag,jmag_err,hmag,hmag_err,kmag,kmag_err,dutycycle,rrmscdpp01p5,rrmscdpp03p0,teff_prov,dist'
t0=time.time(); d=q(f"select {c} from keplerstellar where st_delivname='q1_q17_dr25_stellar'"); print(d.shape,time.time()-t0); d.to_parquet('/home/claude/marion/k2/data/kepstellar.parquet')
for n,s in dict(k2pandc='select * from k2pandc',cumulative='select * from cumulative',ps="select pl_name,hostname,tic_id,default_flag,discoverymethod,disc_year,disc_facility,disc_refname,ra,dec,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,pl_rade,pl_insol,pl_eqt,st_teff,st_rad,st_mass,sy_dist,sy_kmag,sy_kepmag,gaia_dr3_id,gaia_dr2_id,gaia_dr4_id from ps",toi='select * from toi',k2names='select * from k2names',tce="select * from q1_q17_dr25_tce",koisup="select * from q1_q17_dr25_sup_koi").items():
    t0=time.time(); d=q(s)
    if d is None: print(n,'FAILED'); continue
    print(n,d.shape,round(time.time()-t0,1)); 
    for k in d.columns:
        if d[k].dtype==object: d[k]=d[k].astype(str)
    d.to_parquet(f'/home/claude/marion/k2/data/{n}.parquet')
