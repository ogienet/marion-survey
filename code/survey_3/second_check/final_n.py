"""verdicts.csv (requested columns first, extra evidence after) and dips.csv, assembled from the saved results; no new measurement"""
import pandas as pd, numpy as np, pickle, os
B='/home/claude/skeptic/k2r/'; L=pd.read_csv(B+'list.csv'); P=lambda n:pickle.load(open(n,'rb'))
V={
101:('FALLS','real dips but not on the red dwarf: V-shaped and 3.8+-0.2 h long (nothing crossing this star in a 1.19 d orbit can take more than about 1.2 h), a second dip half a period later (98+-18 ppm own, 105+-18 K2SFF), and the light is lost at E+2.0 N+0.5 arcsec, where Gaia has a star 8.0 mag fainter (E+2.5 N+0.8); 0 of 400 fake dips planted on the red dwarf land there. A background eclipsing binary. The offset comes mainly from the first part of C11; the second part alone does not separate the two stars'),
102:('STANDS','K2SFF agrees'),
103:('STANDS','all 13 dips positive; K2SFF weaker (3.8 sigma, 5.6 from its raw flux with my roll model)'),
104:('STANDS','both campaigns on their own: C5 535+-92, C18 595+-113 ppm'),
105:('STANDS','K2SFF weaker (4.0 sigma, 5.6 from its raw flux with my roll model)'),
106:('STANDS','all 6 dips positive; the star 5.3 arcsec away is excluded'),
107:('STANDS','all 3 dips, both parts of C11, exactly at the star in a crowded field. OPEN: one more shallower dip may sit half way between (2873.67; about 930 ppm, 3.4 sigma in my best curve but only 2.3 in the aperture curve and 1.8 in K2SFF), so half the period, 12.815 d, is unlikely but not excluded'),
108:('STANDS','all 20 dips positive; plain aperture only 4.9 sigma, K2SFF 6.6'),
109:('DOUBTFUL','dips are real (25 of 26 positive), but two red dwarfs of one wide pair (same parallax) stand 2.4 arcsec apart in the same pixels and the listed one gives only about 30 percent of the light. The lost light lies on the side of the listed star, yet the brighter one is not safely excluded; a proper two-star fit was not done. Offset is from the pair\'s common light centre. If on the listed star the true depth is about 3 times larger. A single deep dip at 3112.73 was cut out'),
110:('STANDS','all 8 dips positive; plain aperture only 4.0 sigma, K2SFF 4.7. Place loosely fixed (p 0.13). Independent of line 108'),
111:('STANDS','all 7 dips positive'),
112:('STANDS','no wave at the period, no dip half way between'),
113:('STANDS','three campaigns on their own: C2 521+-145, C11a 468+-156, C11b 627+-125 ppm. Period is near 4 thruster cycles but drifts through all thruster phases. K2SFF weak (3.1 sigma, 4.0 in its quietest apertures)'),
114:('STANDS','all 4 dips positive'),
115:('STANDS','one wild dip (3096.1, 3433 ppm, not in K2SFF) makes the depth too large: about 760 ppm without it. K2SFF shows half my depth (3.9 sigma; 666+-142 from its raw flux with my roll model). Independent of line 128'),
116:('STANDS','star 8.8 arcsec away excluded'),
117:('STANDS','independent of a stronger UNLISTED clock on this star (P 1.63053 d), which is cut out here. Gaia sees two nearly equal stars 0.2 arcsec apart: which one dims, and so the true depth, is unknown'),
118:('DOUBTFUL','leans real: passes the 5 sigma bar in my light, at the star, nothing at the 7 other thruster phases or on 3 other stars of the campaign. But the period is 8.003 thruster cycles, the rhythm of the wheel desaturations, so 71 percent of the dips fall on a thruster firing (26 percent for other clocks), and K2SFF gives only 2.6 sigma (3.8 in its quietest aperture, 4.4 from its raw flux with my roll model). The test without the cadences next to firings was not done'),
119:('FALLS','no dip (1.6 sigma, K2SFF 0.9); 25 of 148 other clocks are deeper. Limit (3 sigma) about 420 ppm'),
120:('STANDS','K2SFF agrees. Gaia gives no parallax (close double suspected)'),
121:('FALLS','nothing at the listed star (0.0+-1.1 e/s lost there). The dips belong to the star 2.7 mag brighter, 14.4 arcsec away (E+9 N+11): 770+-161 ppm of that star, 14.9+-3.1 e/s, 7 of 7 dips. The K2SFF aperture for this EPIC lies on that star and leaves out the listed one'),
122:('FALLS','no dip (1.6 sigma, K2SFF 0.9); 27 of 148 other clocks are deeper. Limit (3 sigma) about 1090 ppm'),
123:('DOUBTFUL','something weak at best: 380 to 730 ppm in the 24 spin and trend models tried, but only 2.0 to 3.3 sigma against random clocks; other periods on this star give stronger noise clocks (z 5.7 against 2.6). Fast spinner (0.759 d, 0.4 percent rms); a star 0.9 mag fainter 5.8 arcsec away is not excluded'),
124:('STANDS','all 5 dips positive. K2SFF is deeper because of its first dip (8431 ppm there, 2634 in my light)'),
125:('DOUBTFUL','dips look real (4 of 4, K2SFF 5.8 sigma) but the place is not secure: 2.8+-0.9 arcsec off the star (p 0.01 to 0.06 from fakes planted on it); the first two dips are off, the last two on the star. Gaia has no star there. Plain aperture 4.2 sigma, where noise clocks are as strong'),
126:('FALLS','no dip in either light curve; 88 of 107 other clocks are deeper. Limit (3 sigma) about 200 ppm'),
127:('STANDS','all 4 dips positive; independent of a stronger UNLISTED clock on this star (P 8.39232 d), which is cut out here'),
128:('STANDS','independent of line 115'),
129:('STANDS','32 of 34 dips positive; independent of a stronger UNLISTED clock on this star (P 3.74203 d), which is cut out here'),
130:('STANDS','the star 2.1 arcsec away is excluded'),
131:('STANDS','18 of 19 dips positive. K2SFF only 2.1 sigma (3.5 from its raw flux with my roll model); odd and even dips differ by 2 sigma'),
132:('STANDS','all 28 dips positive'),
133:('FALLS','no dip (0.6 sigma, K2SFF 1.0); 50 of 101 other clocks are deeper. Limit (3 sigma) about 300 ppm'),
134:('STANDS','weakest of those that stand: 5 dips, all positive; K2SFF 4.1 sigma. Independent of line 138'),
135:('FALLS','no dip (0.5 sigma, K2SFF 1.4); 24 of 47 other clocks are deeper. Limit (3 sigma) about 520 ppm'),
136:('STANDS','K2SFF agrees. Period is near 2 thruster cycles but drifts through all thruster phases'),
137:('STANDS','all 12 dips positive; independent of an UNLISTED clock on this star (P 3.04102 d), which is cut out here. Depths differ (plain aperture 751 at 4.3 sigma, K2SFF 576 at 5.0). Place loosely fixed (p 0.15 to 0.21), Gaia has no star within 28 arcsec'),
138:('STANDS','independent of line 134'),
}
# places that come from the finer grid (pos3.py) or the image fit (where.py) instead of the linear fit
OFF={101:(2.0,0.5,0.3,0.15),121:(10.1,12.5,4.9,7.5),137:(-3.7,-2.2,2.1,1.3)}
rows=[];dp=[]
for x in L.itertuples():
    n=int(x.no); r=P(f'{B}out/sig{n}.pkl'); q=P(f'{B}out/pl2_{n}.pkl'); w=P(f'{B}out/wt_{n}.pkl'); s=q['st']; g=q['g']; a=r.get('own_m',r['own']); f=r.get('sff_m',r['sff']); rs=lambda z:r['own'].get('rand_std',1.) if z else r['sff'].get('rand_std',1.)
    fx=lambda d,k:max(d['err'],d['ferr']*k) if d['n_other']<30 and np.isfinite(k) else d['err']
    e=fx(s,s['rand_std']); ea=fx(a,rs(1)); ef=fx(f,rs(0)); v,why=V[n]
    ev=q['ev'] if np.isfinite([y[4] for y in q['ev']]).all() else w['ev']; oe=g['oe']
    if not np.isfinite(oe):
        k=np.array([y[1] for y in ev]); d=np.array([y[3] for y in ev]); u=np.array([y[4] for y in ev]); m=lambda c:((d[c]/u[c]**2).sum()/(1/u[c]**2).sum(),1/np.sqrt((1/u[c]**2).sum())); o1,o2=m(k%2==1),m(k%2==0); oe=abs(o1[0]-o2[0])/np.hypot(o1[1],o2[1])
    E=N=R=eR=''
    if v!='FALLS' or n in OFF:
        E,N,sE,sN=OFF.get(n,(q['E'],q['N'],q['eE'],q['eN'])); R=float(np.hypot(E,N)); eR=float(np.hypot(E/R*sE,N/R*sN))
    H=sorted([h for h in q['H'] if h['sep']<=25],key=lambda h:h['sep']); h5=[h for h in H if h['dG']<5]; t=lambda h:f"{h['sep']:.1f}\" ({h['dG']:+.1f} mag)"
    nb=', '.join(t(h) for h in h5[:5]) if h5 else 'none within 25" brighter than 5 mag below the star'
    if len(h5)>5: nb+=f', {len(h5)-5} more'
    fa=[h for h in H if h['dG']>=5]
    if fa: nb+=f"; {len(fa)} fainter ones, nearest {t(fa[0])}"
    rows.append(dict(no=n,epic=x.epic,period_d=x.period_d,campaigns=x.campaigns,n_dips=len(ev),n_positive=int(sum(y[3]>0 for y in ev)),depth_own_ppm=round(s['depth']*1e6),err_own=round(e*1e6),sigma_own=round(s['depth']/e,1),depth_sff_ppm=round(f['depth']*1e6),sigma_sff=round(f['depth']/ef,1),deepest_other_ppm=round(s['deepest_other']*1e6),n_other=s['n_other'],odd_even_sigma=round(float(oe),1),offset_arcsec=round(R,1) if R!='' else '',offset_err=round(max(eR,0.2),1) if eR!='' else '',neighbours=nb,verdict=v,reason=why,
       offset_E=round(E,1) if E!='' else '',offset_N=round(N,1) if N!='' else '',p_offset=round(q['p_r'],3) if (R!='' and n not in OFF) else '',depth_aperture_ppm=round(a['depth']*1e6),err_aperture=round(ea*1e6),sigma_aperture=round(a['depth']/ea,1),deepest_other_aperture_ppm=round(a['deepest_other']*1e6),sigma_vs_random_clocks=round(s['zcalr'],1) if np.isfinite(s['zcalr']) else '',n_other_deeper=s['rankd'],deepest_other_sff_ppm=round(f['deepest_other']*1e6),depth_half_period_later_ppm=round(w['other half'][0]*1e6),depth_per_campaign=' '.join(f"{c}:{d_*1e6:.0f}+-{s_*1e6:.0f}(n{m_})" for c,(d_,s_,m_) in g['camp'].items() if np.isfinite(d_)),cycles_of_thruster=round(x.period_d/(12*0.0204336),3)))
    A={(y[0],y[1]):y for y in r['ev']}; F={(y[0],y[1]):y for y in r['evf']}
    for c,k,tm,d,u,_ in ev: ap=A.get((c,k)); sf=F.get((c,k)); dp.append(dict(no=n,cycle=int(k),time_bkjd=round(tm,3),depth_ppm=round(d*1e6),err_ppm=round(u*1e6),epic=x.epic,campaign=c[1:],depth_aperture_ppm=round(ap[3]*1e6) if ap else '',depth_sff_ppm=round(sf[3]*1e6) if sf else ''))
d=pd.DataFrame(rows); D=pd.DataFrame(dp).sort_values(['no','time_bkjd']); d.to_csv(B+'verdicts.csv',index=False); D.to_csv(B+'dips.csv',index=False)
pd.set_option('display.width',260); print(d[['no','epic','period_d','n_dips','n_positive','depth_own_ppm','err_own','sigma_own','sigma_vs_random_clocks','sigma_aperture','depth_sff_ppm','sigma_sff','deepest_other_ppm','n_other','n_other_deeper','odd_even_sigma','offset_arcsec','offset_err','p_offset','verdict']].to_string(index=False)); print(d.verdict.value_counts().to_dict(),'dips',len(D),'nan errors',int(D.err_ppm.isna().sum()))
for v in ('STANDS','DOUBTFUL','FALLS'): print(v,list(d[d.verdict==v].no))
g=d[d.verdict=='STANDS']; q=g.depth_sff_ppm/g.depth_own_ppm; print('K2SFF depth / own depth, lines that stand: median %.2f, range %.2f-%.2f; aperture / own median %.2f'%(q.median(),q.min(),q.max(),(g.depth_aperture_ppm/g.depth_own_ppm).median()))
z=D[(D.no==115)]; z2=z[(z.time_bkjd-3096.1).abs()>0.2]; wm=lambda z:(z.depth_ppm/z.err_ppm**2).sum()/(1/z.err_ppm**2).sum(); print('115 with and without the wild dip: %.0f %.0f'%(wm(z),wm(z2))); print('limits (depth+3 err):',{int(a.no):int(a.depth_own_ppm+3*a.err_own) for a in d[d.verdict=='FALLS'].itertuples()})
print(D.head(3).to_string(index=False)); print(d[['no','neighbours']].to_string(index=False))
