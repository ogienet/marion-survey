# the few crowded sky pixels that failed: ask for them in 16 smaller pieces
import sys,os,re; sys.path.insert(0,'/home/claude/marion/k2/code'); import gtap,time,concurrent.futures as cf
O='/home/claude/marion/k2/data/gh/'; px=[int(x) for x in re.findall(r'FAILED \[(\d+)\]',open('/home/claude/marion/k2/log/gaia_hp.log').read())]
C='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,phot_variable_flag,teff,fraction_double_lined,ref_epoch'
def do(a):
    p,k,o=a; f=f'{O}x{p}_{o}_{k}.csv'
    if os.path.exists(f): return
    sh=59-2*o; q=p*4**(o-5)+k; Q=f"SELECT {C} FROM gaiadr4.gaia_source WHERE source_id BETWEEN {q<<sh} AND {((q+1)<<sh)-1} AND parallax>1.2 AND parallax>4*parallax_error AND phot_g_mean_mag<19.8 AND phot_g_mean_mag+5*LOG10(parallax)-10>8.6"
    t0=time.time(); R=gtap.run(Q,tmax=600)
    if R is None or len(R)>=50000:
        print(p,o,k,'FAILED',flush=True)
        if o<8: [do((p,k*4+j,o+1)) for j in range(4)]
        return
    R.to_csv(f+'.t',index=False); os.replace(f+'.t',f); print(p,o,k,len(R),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(4) as ex: list(ex.map(do,[(p,k,7) for p in px for k in range(16)]))
print('DONE',flush=True)
