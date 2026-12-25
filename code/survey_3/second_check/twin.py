"""control for the place test: on stars with a second, strong, unlisted dip clock measure the place of THAT clock too (is a small offset a property of the star's image and not of the claimed dips?);
and the direction of the roll motion on the sky for stars with a hint of an offset"""
import run_sig as rs
from run_sig import *
import place2, contextlib, io
for no in (408,401,423,441,417,438):
    e=int(LIST[LIST.no==no].epic.iloc[0]); c=camps([x for x in LIST.itertuples() if x.no==no][0])[0]; o=load_tpf(e,c); roll_pos(o); w=o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; d=M@o.v[0]; d=d/np.hypot(*d); print(f"#{no} {e} C{c}: roll direction on the sky E{d[0]:+.2f} N{d[1]:+.2f}, roll spread {np.diff(np.percentile(o.s[o.g0],[1,99]))[0]:.2f} px",flush=True)
EXj=json.load(open(B+'out/extra.json'))
for no in (408,403,438,425,411,401):
    r=LIST[LIST.no==no].iloc[0]; e=int(r.epic); p,t,d=EXj[str(e)]
    # swap: the unlisted clock becomes the listed one, the claimed one is cut out
    for m in (rs,place2):
        m.LIST=pd.concat([LIST[LIST.no!=no],pd.DataFrame([dict(no=900+no%100,epic=e,campaigns=str(r.campaigns),period_d=p,t0_bkjd=t,dur_h=d*24)])],ignore_index=True);
    place2.EX={**{k:v for k,v in place2.EX.items() if k!=e}, e:[(r.period_d if no!=408 else 2.2010,r.t0_bkjd if no!=408 else 2144.434,r.dur_h/24)]}
    print(f'-- second clock on the star of #{no}:'); place2.run(e,nos=[900+no%100],keep=False,nn=400)
