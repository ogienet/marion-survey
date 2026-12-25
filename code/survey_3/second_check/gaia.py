import sys, requests, time, glob, os, pandas as pd, io
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
B='/home/claude/skeptic/k2r/'
tg={}
for f in sorted(glob.glob(B+'data/tpf/*.gz')):
    e=int(os.path.basename(f).split('-')[0]);
    if len(sys.argv)>1 and str(e) not in sys.argv[1:]: continue
    if e in tg: continue
    p=fits.getheader(f,0); tg[e]=(p['RA_OBJ'],p['DEC_OBJ'],p.get('KEPMAG'))
def q(e):
    ra,dec,k=tg[e]
    out=f'{B}data/gaia/{e}.csv'
    if os.path.exists(out): return e,'have'
    adql=f"SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,radial_velocity,phot_variable_flag,ipd_frac_multi_peak FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{45/3600.}))"
    for k in range(5):
        try:
            r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql),timeout=90)
            if r.status_code==200 and r.text.startswith('source_id'):
                open(out,'w').write(r.text); return e,len(r.text.splitlines())-1
            st=f'http {r.status_code} {r.text[:100]!r}'
        except Exception as ex: st=type(ex).__name__
        time.sleep(3+4*k)
    return e,st
with ThreadPoolExecutor(4) as ex:
    for r in ex.map(q,tg): print(*r,flush=True)
