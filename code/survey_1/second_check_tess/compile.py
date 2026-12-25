# collect the per-line results into verdicts.csv: depth and clock tests (run.py / deep.py) + place of the light loss (loc.py); my own reading in overrides.json wins
import json,glob,os,numpy as np,pandas as pd,sys
B='/home/claude/skeptic/tess/'
L=pd.concat([pd.read_csv(B+x) for x in ('list.csv','list_extra.csv','list_extra2.csv','list_extra3_used.csv') if os.path.exists(B+x)],ignore_index=True); ov=json.load(open(B+'code/overrides.json')) if os.path.exists(B+'code/overrides.json') else {}
rows=[]
for r in L.itertuples():
    f=[x for x in (B+'logs/L%02d_deep.json'%r.no,B+'logs/L%02d.json'%r.no) if os.path.exists(x)]
    if not f: rows.append(dict(no=r.no,tic=r.tic,period_d=r.period_d,verdict='NOT DONE')); continue
    o=json.load(open(f[0]))
    if not o.get('n'): rows.append(dict(no=r.no,tic=r.tic,period_d=r.period_d,sectors='',n_dips=0,verdict='TOO WEAK TO SAY',reason='no dip covered by the sectors used')); continue
    lf=B+'logs/loc%02d.json'%r.no; q=json.load(open(lf)) if os.path.exists(lf) else None
    s=o['sigma']; bs=o['best_sigma']; dm=o['deepest_other_sigma']; re=0.00917; why=[]; lim=max(o['depth'],0)+2*o['err']; rl=np.sqrt(lim*1e-6)*r.R_star/re; rp=np.sqrt(max(o['depth'],0)*1e-6)*r.R_star/re
    if q:
        off,oe,tdq,dqm=q['offset'],q['err1d'],q['tdq'],max(q['dq95'],9.); nbs=[x for x in q['nb'] if x['need']<=1.0]; al=[x for x in nbs if x['dq']<=max(9.,1.3*q['dq95'],tdq+4)]
        better=[x for x in nbs if x['dq']<tdq-9]
    else: off,oe,tdq,dqm=o.get('offset',np.nan),o.get('offset_err',np.nan),o.get('target_dq',np.nan),max(9.,o.get('dq95',9.)); al=[x for x in (o.get('allowed') or []) if x['need']<=1.0]; better=[x for x in al if x['dq']<tdq-9]; nbs=al
    if bs<3.5 and s<3.5:
        if rl<=1.05: v='FALLS'; why.append('no dip at the clock (%.1f sigma; best within +-0.03 d %.1f, other clocks reach %.1f); 2-sigma limit %.0f ppm = %.2f Earth radii'%(s,bs,dm,lim,rl))
        else: v='TOO WEAK TO SAY'; why.append('dip not seen (%.1f sigma; best within +-0.03 d %.1f) but the 2-sigma limit %.0f ppm = %.2f Earth radii'%(s,bs,lim,rl))
    elif better and off>10: v='FALLS'; x=better[0]; why.append('dip is real (%.1f sigma) but the light is lost %.0f" away, at a T=%.1f star that dims by %.0f%%'%(s,off,x['T'],100*x['need']))
    elif s<4 and bs<4: v='DOUBTFUL'; why.append('only %.1f sigma'%bs)
    elif dm>=bs: v='DOUBTFUL'; why.append('other clock times go deeper')
    elif abs(o['odd_even_sigma'])>3.5: v='DOUBTFUL'; why.append('odd and even dips differ')
    elif al: v='DOUBTFUL'; why.append('neighbour not excluded: '+'; '.join('%.0f" T%.1f'%(a['sep'],a['T']) for a in al[:3]))
    else: v='STANDS'; why.append('%.1f sigma, deepest of %d other clocks %.1f sigma, light lost at the star, about %.1f Earth radii'%(s,o['n_other'],dm,rp))
    nb='; '.join('%.1f" T%.1f needs %.0f%% dchi2 %.0f'%(a['sep'],a['T'],100*a['need'],a['dq']-tdq) for a in nbs[:3]) or 'none bright enough'
    if al and not better: nb='NOT EXCLUDED: '+'; '.join('%.1f" T%.1f needs %.0f%%'%(a['sep'],a['T'],100*a['need']) for a in al[:3])
    d=dict(no=r.no,tic=r.tic,period_d=r.period_d,sectors=' '.join(str(p[0]) for p in o['per_sector']),n_dips=o['n'],depth_ppm=round(o['depth']),err_ppm=round(o['err']),sigma=round(s,1),deepest_other_ppm=round(o['deepest_other']),n_other=o['n_other'],odd_even_sigma=round(o['odd_even_sigma'],1) if o['odd_even_sigma']==o['odd_even_sigma'] else '',offset_arcsec='%.1f+-%.1f'%(off,oe) if off==off else '',neighbours=nb,verdict=v,reason='; '.join(why),best_sigma=round(bs,1),deepest_other_sigma=round(dm,1),half_phase_sigma=round(o['half_sigma'],1),limit_2s_ppm=round(lim),limit_2s_Re=round(rl,2),loss_dchi2_target=round(tdq,1))
    if str(r.no) in ov: d.update(ov[str(r.no)])
    rows.append(d)
D=pd.DataFrame(rows); D.to_csv(B+'verdicts.csv',index=False)
if len(sys.argv)>1: pd.set_option('display.width',330,'display.max_rows',99,'display.max_colwidth',150); print(D[['no','tic','period_d','n_dips','depth_ppm','err_ppm','sigma','best_sigma','deepest_other_sigma','n_other','odd_even_sigma','half_phase_sigma','offset_arcsec','loss_dchi2_target','verdict','limit_2s_Re','reason']].to_string(index=False)) if sys.argv[1]=='full' else print(D[['no','tic','period_d','depth_ppm','err_ppm','sigma','deepest_other_sigma','offset_arcsec','verdict','neighbours']].to_string(index=False))
