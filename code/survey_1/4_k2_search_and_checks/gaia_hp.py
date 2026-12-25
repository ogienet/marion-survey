import sys,os; sys.path.insert(0,'/home/claude/marion/k2/code'); import gtap,time,io,pandas as pd,numpy as np,concurrent.futures as cf,hpx
O='/home/claude/marion/k2/data/gh/'; os.makedirs(O,exist_ok=True)
g=pd.read_pickle('/home/claude/marion/gaia_md.pkl').head(2000); p=hpx.ang2pix_nest(5,g.ra.values,g.dec.values); q=(g.source_id.values>>49); print('healpix check, agreement',np.mean(p==q),flush=True)
d=pd.read_parquet('/home/claude/marion/k2/data/presel.parquet'); k=pd.read_parquet('/home/claude/marion/k2/data/presel_kep.parquet')
px=np.concatenate([hpx.ang2pix_nest(5,d.ra.values,d.dec.values),hpx.ang2pix_nest(5,k.ra.values,k.dec.values)]); u,c=np.unique(px,return_counts=True); print('level-5 pixels',len(u),flush=True)
N=10; ch=[u[i:i+N] for i in range(0,len(u),N)]
C='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,phot_variable_flag,teff,fraction_double_lined,ref_epoch'
def do(j,pix=None,tag=None):
    pix=ch[j] if pix is None else pix; tag=tag or f'{j:04d}'; f=f'{O}{tag}.csv'
    if os.path.exists(f): return
    r=[]; 
    for x in sorted(pix):
        if r and r[-1][1]==x-1: r[-1][1]=x
        else: r.append([x,x])
    w=' OR '.join(f'source_id BETWEEN {int(a)<<49} AND {((int(b)+1)<<49)-1}' for a,b in r)
    Q=f"SELECT {C} FROM gaiadr4.gaia_source WHERE ({w}) AND parallax>1.2 AND parallax>4*parallax_error AND phot_g_mean_mag<19.8 AND phot_g_mean_mag+5*LOG10(parallax)-10>8.6"
    t0=time.time(); R=gtap.run(Q,tmax=900)
    if R is None or len(R)>=50000:
        if len(pix)>1: h=len(pix)//2; do(j,pix[:h],tag+'a'); do(j,pix[h:],tag+'b')
        else: print(tag,'FAILED',pix,flush=True)
        return
    R.to_csv(f+'.t',index=False); os.replace(f+'.t',f); print(tag,len(pix),len(R),round(time.time()-t0),flush=True)
with cf.ThreadPoolExecutor(4) as ex: list(ex.map(do,range(len(ch))))
print('DONE',flush=True)
