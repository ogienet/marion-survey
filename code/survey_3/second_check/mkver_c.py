"""verdicts.csv from the saved measurements (PLD curve = own); verdicts and reasons in out/verdict_c_text.json (no -> [verdict, reason]); a line without a text gets the rule-based verdict and says so"""
import pickle, pandas as pd, numpy as np, json, os, csv, sys
sys.path.insert(0,'/home/claude/skeptic/k2r/code')
B='/home/claude/skeptic/k2r/'; L=pd.read_csv(B+'list_c.csv'); P=lambda f:pickle.load(open(B+'out/'+f,'rb')); ex=lambda f:os.path.exists(B+'out/'+f)
VT=json.load(open(B+'out/verdict_c_text.json')) if ex('verdict_c_text.json') else {}
OV=json.load(open(B+'out/place_override.json')) if ex('place_override.json') else {}
from analyse import load_tpf,gaia_px,camps,EPOCH
NBF=B+'out/neighbours.json'; NB=json.load(open(NBF)) if os.path.exists(NBF) else {}
def nbs(x):
    k=str(x.epic)
    if not os.path.exists(f'{B}data/gaia/{x.epic}.csv'): return 'Gaia not read yet'
    if k not in NB:
        c=camps(x)[0]; G=gaia_px(load_tpf(int(x.epic),c),int(x.epic),EPOCH[c]); g0=float(G.phot_g_mean_mag[0]); H=G[(G.sep>0)&(G.sep<=25)].sort_values('sep'); NB[k]=[(round(float(a),1),None if not np.isfinite(m) else round(float(m)-g0,1)) for a,m in zip(H.sep,H.phot_g_mean_mag)]
        json.dump(NB,open(NBF,'w'))
    h=NB[k]; t=lambda a:f"{a[0]:.1f} arcsec ({a[1]:+.1f} mag)" if a[1] is not None else f"{a[0]:.1f} arcsec (no magnitude)"
    return ('; '.join(t(a) for a in h[:6])+(f'; {len(h)-6} more' if len(h)>6 else '')) if h else 'none within 25 arcsec'
H2=P('half2.pkl') if ex('half2.pkl') else {}
rows=[]
for x in L.itertuples():
    n=x.no
    if not ex(f't{n}.pkl'): continue
    t=P(f't{n}.pkl'); o,s=t['roll' if n==743 else 'pld'],t['sff']; sg=o['d']/o['err']; ss=s['d']/s['err']; R=eR=np.nan
    if ex(f'prf{n}.pkl'): w=P(f'prf{n}.pkl'); R=float(np.hypot(w['E'],w['N'])); u=np.array([w['E'],w['N']])/max(R,1e-9); eR=float(np.hypot(u[0]*w['sE'],u[1]*w['sN']))
    elif ex(f'pl2_{n}.pkl'): w=P(f'pl2_{n}.pkl'); R,eR=w['R'],w['eR']
    if str(n) in OV: R,eR=OV[str(n)][:2] if OV[str(n)] else (np.nan,np.nan)   # null: saturated star, the image fit cannot decide
    eR=max(eR,0.3)
    if str(n) in VT: v,why=VT[str(n)]
    else: v='FALLS' if sg<3 and ss<3 else ('STANDS' if sg>=5 and o['oth']<o['d'] else 'DOUBTFUL'); why='interim: judged by rule from depth, shifted clocks and K2SFF only'
    place=np.isfinite(R) and (v!='FALLS' or str(n) in OV)
    rows.append(dict(no=n,epic=x.epic,period_d=x.period_d,campaigns=x.campaigns,n_dips=o['n'],n_positive=o['npos'],depth_own_ppm=round(o['d']*1e6),err_own=round(o['err']*1e6),sigma_own=round(sg,1),depth_sff_ppm=round(s['d']*1e6),sigma_sff=round(ss,1),deepest_other_ppm=round(o['oth']*1e6),n_other=o['no'],odd_even_sigma=round(o['oe'],1),half_phase_sigma=round(float(max(q[5] for q in H2[n]['PLD']) if n in H2 and H2[n]['PLD'] else o['half']),1),offset_arcsec=round(R,1) if place else '',offset_err=round(eR,1) if place else '',neighbours=nbs(x),verdict=v,reason=why))
d=pd.DataFrame(rows); d.to_csv(B+'verdicts_c.csv.part',index=False,quoting=csv.QUOTE_NONNUMERIC); os.replace(B+'verdicts_c.csv.part',B+'verdicts_c.csv'); print(d.verdict.value_counts().to_dict(),len(d),'lines')
for v in ('STANDS','DOUBTFUL','FALLS'): print(v,list(d[d.verdict==v].no))
if __name__=='__main__' and len(sys.argv)>1:
    pd.set_option('display.width',250); print(d.drop(columns=['neighbours','reason']).to_string(index=False))
