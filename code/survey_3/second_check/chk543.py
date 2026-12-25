import run_sig as rs, prf2, place2
from run_sig import *
import io, contextlib, copy
def line(no,e,c,P,T0,d):
    for m in (rs,prf2,place2): m.LIST=pd.concat([m.LIST[m.LIST.no!=no],pd.DataFrame([dict(no=no,epic=e,campaigns=str(c),period_d=P,t0_bkjd=T0,dur_h=d)])],ignore_index=True)
def show(txt): return [l for l in txt.splitlines() if ('3.9"' in l or 'free place' in l or 'listed star alone' in l)]
def go(no,lab,**kw):
    f=io.StringIO()
    with contextlib.redirect_stdout(f): prf2.go(no,**kw)
    print('##',lab); print('\n'.join(x[:430] for x in show(f.getvalue())),flush=True)
if sys.argv[1]=='a':
    for rad in (3.0,3.6,5.0): go(543,f'pixels within {rad} px',rad=rad)
    ch=prf2.CH['212343667']['6']; o0=dict(ch)
    for kw in (dict(dt=0.5),dict(dt=1.25),dict(win=5.0,deg=4),dict(win=2.0,deg=5),dict(r=2.1),dict(r=3.6)):
        ch.update(o0); ch.update(kw); go(543,f'trend/aperture {kw}')
    ch.update(o0)
if sys.argv[1]=='b':
    # brightness ratio of the pair changed by 25 percent, and the unlisted second clock of the pair
    for f in (0.75,1.3):
        o=load_tpf(212343667,6); G=gaia_px(o,212343667,EPOCH[6]); go(543,f'companion {f} x its Gaia brightness',ratio={1:f*10**(-0.4*((0.5*(G.phot_rp_mean_mag[1]+G.phot_g_mean_mag[1]))-(0.5*(G.phot_rp_mean_mag[0]+G.phot_g_mean_mag[0]))))})
    prf2.EX.pop(212343667,None); line(943,212343667,6,7.6045,2391.117,2.0); go(943,'second, unlisted clock 7.6045 d on the same pair'); go(543,'line 543 again with that clock cut out as a line')
