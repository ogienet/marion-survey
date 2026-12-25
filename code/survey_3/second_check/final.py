"""final verdicts.csv (requested columns first, extra evidence after) and dips.csv (every single dip)"""
import pandas as pd, numpy as np, pickle, os, json
B='/home/claude/skeptic/k2r/'; L=pd.concat([pd.read_csv(B+f) for f in ('list.csv','list_extra.csv','list_extra2.csv')],ignore_index=True)
S=pd.read_csv(B+'out/stars.csv').set_index('epic'); P=lambda n:pickle.load(open(n,'rb')) if os.path.exists(n) else None
V={
1:('STANDS','13 of 13 dips, both campaigns, light lost at the star. Star is an unresolved close pair (Gaia RUWE 12.7, two spin periods 1.50 and 0.63 d): which of the two dims is unknown'),
2:('STANDS','12 of 12 dips, both campaigns, exactly at the star, no neighbour'),
3:('STANDS','both campaigns; independent of lines 13 and 19 (other dips cut out: 8.7 sigma)'),
4:('FALLS','no dip in either light curve (1.1 and 1.3 sigma); 127 of 285 other clocks are deeper. Limit (3 sigma) about 1400 ppm'),
5:('STANDS','8 of 8 dips, both campaigns; 0.44 d spin modelled'),
6:('STANDS','not a leftover of a stronger UNLISTED clock on this star (P 2.2551 d): 6.3 sigma with those dips cut out. Last third of the campaign is shallower (515+-371 against about 1750 ppm)'),
7:('FALLS','nothing at the star (-169+-339 ppm). K2SFF shows 12 sigma only because its aperture takes in light lost 16.2 arcsec away (E+14 N-8, image edge, near a G 15.4 background star and G 20 stars). Claimed length also too long for this star'),
8:('STANDS','29 of 29 dips, both campaigns; 0.63 d spin modelled'),
9:('STANDS','34 of 36 dips positive, both campaigns'),
10:('STANDS','8 of 8 dips in three campaigns, no dip half way between'),
11:('STANDS','9 of 9 dips, one campaign; not a leftover of a stronger UNLISTED clock (P 3.7930 d): 7.2 sigma with those dips cut out. Position only loosely fixed'),
12:('STANDS','124 dips, both campaigns, no sine wave'),
13:('STANDS','10 of 10 dips, both campaigns; independent of lines 3 and 19'),
14:('STANDS','10 of 10 dips, exactly at the star, no neighbour'),
15:('STANDS','18 of 20 dips positive, both campaigns, at the star'),
16:('FALLS','no dip in either light curve (0.4 and -0.1 sigma) in three campaigns; anything above about 260 ppm is excluded'),
17:('STANDS','both campaigns on their own (4.0 and 4.2 sigma); 7.5 sigma in the pixel-weighted curve; independent of line 4'),
18:('STANDS','weakest of those that pass: 4.6 sigma own, 6.0 K2SFF, but only 3.3 in the pixel-weighted curve and hardly above the best noise clocks (5.5 against 5.2). Not a leftover of the UNLISTED 3.7930 d clock or of line 11'),
19:('STANDS','both campaigns; independent of lines 3 and 13'),
20:('STANDS','weak in K2SFF (4.4 sigma). Three campaigns agree; not a leftover of a stronger UNLISTED clock (P 5.5166 d, close to half this period): 0 of 18 dips coincide. A 2 sigma hint of shallower dips half way between'),
21:('STANDS','6 of 6 dips, one campaign'),
22:('STANDS','not a leftover of line 28 or of an UNLISTED clock (P 3.0747 d): 7.0 sigma with those cut out. Last third of the campaign shallower (483+-300 ppm)'),
23:('DOUBTFUL','leans real: 5 of 5 dips, 6.8 sigma own, nothing wrong found. Fails only on K2SFF: 3.4 sigma (3.7 in its quietest aperture), noise clocks there are as strong; K2SFF raw flux with my roll model gives 4.5 sigma'),
24:('STANDS','strong in both (10.1 and 9.2 sigma), at the star. Depths are uneven (chi2 30 for 8) and dips short and V-like, so a grazing geometry is likely and a grazing star pair is not excluded'),
25:('STANDS','35 of 40 dips positive; not a leftover of an UNLISTED clock (P 3.0481 d): 9.3 sigma with those cut out'),
26:('FALLS','2.5 sigma own, 0.8 K2SFF; 13 of 308 other clocks are deeper; not a leftover of line 21. Limit (3 sigma) about 1150 ppm, so a shallow dip is not excluded'),
27:('STANDS','8 of 8 usable dips; the first claimed dip falls in 10 h of bad data at the start of campaign 16 and was not used; K2SFF kept it, which partly explains its lower depth'),
28:('STANDS','9 of 9 dips; independent of line 22 and of the UNLISTED 3.0747 d clock (6.3 sigma with those cut out)'),
29:('STANDS','weak (4.1 sigma own, 6.3 K2SFF), 17 of 19 dips positive. A second star 1.6 mag fainter sits 1.6 arcsec away and cannot be separated: which of the two dims is unknown'),
30:('STANDS','5 of 5 dips, at the star, no neighbour'),
31:('STANDS','14 of 16 dips positive, at the star once its place during the dips is used'),
32:('DOUBTFUL','dips are real and at the star, but the clock looks wrong by a factor of two: equally deep dips lie half way between (3395+-580 against 3649+-580 ppm pixel-weighted; phase 0.500 is the deepest of all 600 other clocks). True period most likely 9.47 d'),
33:('STANDS','10 of 11 dips positive; independent of lines 36 and 37'),
34:('STANDS','12 of 12 dips, 10 sigma in each campaign. EXCEPTION to the K2SFF rule: the published K2SFF curve gives only 3.5 sigma because it cannot follow the 1.11 d spin; its raw flux with my spin and roll model gives 5058+-439 ppm (11.5 sigma)'),
35:('STANDS','light is lost by star A, the red dwarf and listed target (24+-2 e/s = 1088 ppm of A), not by the background star B 8.6 arcsec away (1+-2 e/s). Independent of an UNLISTED clock (P 5.6136 d)'),
36:('FALLS','no dip in either light curve (0.6 and -0.7 sigma); 62 of 130 other clocks are deeper. Limit (3 sigma) about 900 ppm'),
37:('DOUBTFUL','more likely real than not: 5.5 and 5.2 sigma, no other clock deeper. But its place is not secure (all dips together put the lost light 7.1 arcsec off the star, p 0.004 to 0.03 from fake dips planted on the star, and the two halves of the data disagree on where), and in my aperture curve it hardly beats the best noise clock (5.9 against 5.7)'),
38:('STANDS','weak, only 4 dips (5.1 and 4.4 sigma). Light lost by star A, the red dwarf (17+-3 e/s = 756 ppm of A), not B (3+-3 e/s). Independent of line 35 and of the UNLISTED 5.6136 d clock (ratio 4.02, no dips coincide)'),
39:('STANDS','15 of 16 dips positive. K2SFF 3.4 sigma in its default aperture, 4.3 in its quietest, 6.1 from its raw flux with my roll model. Gaia sees a close double (two peaks in 97 percent of scans, no parallax): which star dims and its size are unknown'),
40:('FALLS','no dip on either star (0.0 and 0.6 sigma); 230 of 306 other clocks are deeper. Limit (3 sigma) about 210 ppm of both stars together'),
41:('STANDS','106 dips, no sine wave, at the star, no neighbour; faint star'),
42:('FALLS','no dip in either half of campaign 11 (1.1 and 0.8 sigma; pixel-weighted 116+-133 ppm). Limit (3 sigma) about 520 ppm'),
43:('STANDS','24 of 26 dips positive, at the star, no neighbour'),
44:('STANDS','177 dips, no sine wave, equal odd and even dips, at the star, no neighbour'),
45:('DOUBTFUL','3.7 sigma own (4.3 pixel-weighted), 5.5 K2SFF (3.9 in its quietest aperture); 9 noise clocks are as strong in my data; signal fades to 158+-346 ppm in the last third; place not fixed (star or the one 11.0 arcsec away)'),
46:('STANDS','period is within 0.2 percent of two thruster cycles, but the dips keep their depth at every roll position and drift 3.7 h against the thrusters: not a roll effect'),
47:('STANDS','32 of 33 dips positive, at the star'),
48:('STANDS','very crowded field: my simple aperture gives 3.4 sigma, the pixel-weighted curve 1794+-179 ppm (10.0 sigma, 19 of 19 dips, both halves of campaign 11). At the star within 0.6 arcsec; only a star 4.9 mag fainter at 1.6 arcsec stays possible (would need 20 percent dips)'),
}
rows=[];dp=[]
for x in L.itertuples():
    r=P(f'{B}out/sig{x.no:02d}.pkl'); o,s,g=r['own'],r['sff'],r['g']; W=P(f'{B}out/where{x.no:02d}.pkl'); ST=P(f'{B}out/stress{x.no:02d}.pkl'); O=P(f'{B}out/offsig2_{x.no:02d}.pkl'); E=P(f'{B}out/emp{x.no:02d}.pkl'); T=P(f'{B}out/wt{x.no:02d}.pkl'); R=P(f'{B}out/sffraw{x.no:02d}.pkl'); RG=P(f'{B}out/range{x.no:02d}.pkl')
    fix=lambda q: max(q['err'],q['ferr']*q['rand_std']) if q['n_other']<30 else q['err']
    eo,es=fix(o),fix(s); v,why=V[x.no]
    off=eoff=''
    if x.no==7: off,eoff=16.2,0.2
    elif v!='FALLS':
        if E: off,eoff=round(float(E['off']),1),round(float(E['o68']),1)
        elif O: off,eoff=round(O['off'],1),round(O['off68'],1)
        if eoff!='': eoff=max(eoff,0.5)
    nb=eval(S.loc[x.epic,'nb']) if x.epic in S.index else []; nb=[a for a in nb if a[1]<5]
    if len(nb)>6: nt=f'crowded: {len(nb)} stars within 22" up to 5 mag fainter; nearest '+', '.join(f'{a[0]}" ({a[1]:+.1f} mag)' for a in nb[:4])
    else: nt=', '.join(f'{a[0]}" ({a[1]:+.1f} mag)' for a in nb) or 'none within 22"'
    sb=ST.get('sffb') if ST else None
    rows.append(dict(no=x.no,epic=x.epic,period_d=x.period_d,campaigns=x.campaigns,n_dips=o['ndips'],depth_own_ppm=round(o['depth']*1e6),err_own=round(eo*1e6),sigma_own=round(o['depth']/eo,1),depth_sff_ppm=round(s['depth']*1e6),sigma_sff=round(s['depth']/es,1),deepest_other_ppm=round(o['deepest_other']*1e6),n_other=o['n_other'],odd_even_sigma=round(g['oe'],1),offset_arcsec=off,neighbours=nt,verdict=v,reason=why,
      offset_err=eoff,n_other_deeper=o['rankd'],deepest_other_sff_ppm=round(s['deepest_other']*1e6),depth_pixweighted_ppm=round(T['s']['depth']*1e6) if T else '',sigma_pixweighted=round(T['s']['sig'],1) if T else '',sigma_sff_quietest_aperture=round(sb['sig'],1) if sb else '',sigma_sff_raw_my_model=round(R['sig'],1) if R else '',search_z_own=round(RG['own']['z'],1) if RG else '',search_best_noise_own=round(max(RG['own']['anti'],RG['own']['dip']),1) if RG else ''))
    F={(a[0],a[1]):a for a in r['evf']}
    for a in r['ev']:
        b=F.pop((a[0],a[1]),None); dp.append(dict(no=x.no,epic=x.epic,campaign=a[0],k=a[1],t_bkjd=round(a[2],3),depth_own_ppm=round(a[3]*1e6),err_own=round(a[4]*1e6),coverage=round(a[5],2),depth_sff_ppm=round(b[3]*1e6) if b else '',err_sff=round(b[4]*1e6) if b else ''))
    for b in F.values(): dp.append(dict(no=x.no,epic=x.epic,campaign=b[0],k=b[1],t_bkjd=round(b[2],3),depth_own_ppm='',err_own='',coverage='',depth_sff_ppm=round(b[3]*1e6),err_sff=round(b[4]*1e6)))
d=pd.DataFrame(rows); d.to_csv(B+'verdicts.csv',index=False); D=pd.DataFrame(dp); D['t_bkjd']=D.t_bkjd; D.sort_values(['no','t_bkjd']).to_csv(B+'dips.csv',index=False)
print(d[['no','epic','period_d','n_dips','depth_own_ppm','err_own','sigma_own','depth_sff_ppm','sigma_sff','deepest_other_ppm','n_other','n_other_deeper','odd_even_sigma','offset_arcsec','offset_err','sigma_pixweighted','sigma_sff_quietest_aperture','sigma_sff_raw_my_model','search_z_own','search_best_noise_own','verdict']].to_string(index=False)); print(d.verdict.value_counts().to_dict(), 'dips listed',len(D),'shifted clocks',d.n_other.sum())
