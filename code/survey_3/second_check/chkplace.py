"""place test repeated with other pixel sets and trends.  usage: chkplace.py no sep [more no sep ...]"""
import run_sig as rs, prf2, io, contextlib
from run_sig import *
a=sys.argv[1:]
for no,sep in zip(a[::2],a[1::2]):
    no=int(no); r=[x for x in LIST.itertuples() if x.no==no][0]; e=int(r.epic); cs=camps(r); G=gaia_px(load_tpf(e,cs[0]),e,EPOCH[cs[0]]); print(f'#{no} {e}'); print(G[(G.sep<14)][['sep','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','parallax_error','pmra','pmdec','ruwe','ipd_frac_multi_peak']].head(6).round(2).to_string())
    for lab,kw,rad,part in (('standard',{},4.2,None),('2.6 px',{},2.6,None),('3.4 px',{},3.4,None),('5.5 px',{},5.5,None),('trend 0.5 d',dict(dt=.5),4.2,None),('trend 1.5 d',dict(dt=1.5),4.2,None),('other roll',dict(win=8.,deg=4),4.2,None),('first half',{},4.2,'first'),('second half',{},4.2,'second')):
        ch0={c:dict(CH[str(e)][str(c)]) for c in cs}
        for c in cs: prf2.CH[str(e)][str(c)].update(kw)
        f=io.StringIO()
        try:
            with contextlib.redirect_stdout(f): prf2.go(no,rad=rad,nn=300,part=part,save=False)
            L=f.getvalue().splitlines(); t=[l for l in L if l.strip().startswith(sep+'"')]; print(f'   {lab}: '+L[0].split('alone:')[1].strip()+' | '+(t[0].strip()[:330] if t else '-')+' | '+L[-1].strip()[:90],flush=True)
        except Exception as ex: print('   ',lab,type(ex).__name__,ex)
        for c in cs: prf2.CH[str(e)][str(c)].clear(); prf2.CH[str(e)][str(c)].update(ch0[c])
