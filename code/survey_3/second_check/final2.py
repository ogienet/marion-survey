"""verdicts.csv (requested columns), verdicts_extra.csv (more evidence) and dips.csv (every single dip).  Own depths: pixel-weighted own light curve (weights learnt from other times, dips cut out)"""
import pickle, pandas as pd, numpy as np, json
B='/home/claude/skeptic/k2r/'; L=pd.read_csv(B+'list.csv'); P=lambda f:pickle.load(open(B+'out/'+f,'rb')); EX=json.load(open(B+'out/extra.json'))
V={
401:('STANDS','19 of 19 dips positive; 6.1 sigma own, 5.4 in K2SFF, no other clock reaches half the depth. The lost light sits 5.4+-2.6 arcsec off along the telescope roll (motion leftover) and Gaia has no star there. Independent of a stronger UNLISTED clock on this star (15.562 d)'),
402:('STANDS','6 of 6 dips, both curves, at the star, no neighbour, nothing half a period away'),
403:('STANDS','15 of 16 usable dips positive, own and K2SFF agree, at the star. Odd and even dips differ by 2.0 sigma (3.1 in K2SFF), not enough to reject. Independent of an UNLISTED clock (1.8284 d; close to 2:1, but only 1 of 21 dips coincides and overlapping ones are cut out)'),
404:('STANDS','4 dips, all positive, 6.0 sigma own and 5.1 in K2SFF; the deepest other clock reaches 65 percent of the depth. At the star, the one 12.7 arcsec away is excluded. Independent of line 413'),
405:('DOUBTFUL','weak: 4.5 sigma in my best curve but 3.2 to 3.8 with other trend models, 3.4 in the simple aperture and 2.0 in K2SFF. Campaign 5 carries it (588+-135 ppm), campaign 16 alone gives 283+-143. Place, odd/even and half phase are fine, so it leans real but is not proven'),
406:('STANDS','13 of 14 dips positive, 7.4 sigma own (4.5 simple aperture, 3.2 K2SFF), at the star; the star 3.4 arcsec away would need 8 percent dips and is excluded'),
407:('DOUBTFUL','weak: 2.5 sigma in my best curve, 3.5 in the simple aperture, 1.7 in K2SFF; the best noise clock reaches 94 percent of the depth. With the period slightly free (4.4467 d) it grows only to 3.6 to 4.0 sigma (15 of 16 dips positive, at the star). Not proven'),
408:('STANDS','real, but the claimed period is slightly off: at 2.2010 d the dip is 453+-68 ppm (6.7 sigma own, 4.4 simple aperture, 5.3 K2SFF) with even depth; at the claimed 2.20248 d it smears to 4.9 sigma (3.2 and 3.9) and grows through the campaign. Offset at the better clock 4.4+-1.8 arcsec, along the roll motion, no Gaia star there, the one at 10.0 arcsec excluded. Independent of a stronger UNLISTED clock (5.1287 d)'),
409:('STANDS','among the weakest that pass: 5.3 sigma in my best curve, 4.0 in the simple aperture; K2SFF (312+-161 ppm, 1.9 sigma) is too noisy to decide. 17 of 19 dips positive, even depth, at the star. Independent of a stronger UNLISTED clock (5.4222 d)'),
410:('STANDS','the dip is on the faint red dwarf itself: 1.4 percent of ITS light, 42 of 43 dips positive. The star 5.2 arcsec away, 2.4 mag brighter and at the same distance and motion, is excluded (chi2 worse by 126), so is the one at 10.7 arcsec. Simple aperture (540 ppm) and K2SFF (762 ppm) hold mostly the light of those brighter stars'),
411:('STANDS','23 of 25 dips positive, both curves, at the star. Independent of a stronger UNLISTED clock (6.5306 d)'),
412:('STANDS','among the weakest that pass: 5.2 sigma in my best curve, 3.7 in the simple aperture, 2.1 in K2SFF (one glitch there). 28 of 29 dips positive, even depth, and it is the strongest dip clock of a blind search of this star. At the star, but only to +-2.9 arcsec'),
413:('STANDS','7 of 8 dips positive, both curves, at the star, the one 12.7 arcsec away excluded. Independent of line 404'),
414:('STANDS','13 of 13 dips, both campaigns agree (507+-88 and 613+-91 ppm), at the star; the faint star 3.2 arcsec away would need 11 percent dips and is excluded'),
415:('FALLS','no dip: 2.0 sigma own, 1.7 simple aperture, 1.2 K2SFF; only 53 of 94 single dips positive; 5 to 8 percent of random clocks are as strong. Anything deeper than about 130 ppm is excluded'),
416:('STANDS','4 of 4 dips, own and K2SFF agree, at the star; the star 2.0 arcsec away (4.9 mag fainter) would need 10 percent dips and fits worse. Independent of an UNLISTED clock (2.7938 d)'),
417:('STANDS','8 of 8 dips, both curves, at the star'),
418:('STANDS','6 of 6 dips, both campaigns, at the star, no second dip at any of 890 other clocks. The dips are V-shaped and only about 1 h long for an 18.7 d period: a grazing path, and a grazing pair of stars cannot be excluded from the light curve alone'),
419:('STANDS','80 of 100 dips positive, both campaigns (405+-82 and 571+-103 ppm), nothing half a period away, at the star'),
420:('STANDS','only 2 dips fall in usable data (1951.84 and 1970.51); they are alike, each near 8 sigma, box-shaped and at the star, all neighbours on the pixels excluded. Campaign 0 before 1936, where the claimed first dip lies, has no fine pointing and is useless, so the period rests on two dips'),
421:('FALLS','no dip in either curve (0.8 sigma own, -1.0 K2SFF); 103 of 272 other clocks are deeper. Anything deeper than about 620 ppm is excluded'),
422:('STANDS','25 of 26 dips positive, both campaigns (368+-57 and 439+-68 ppm), at the star; the star 5.8 arcsec away is excluded'),
423:('STANDS','8 of 8 dips, 6.1 sigma own, 3.5 K2SFF, no neighbour. Place 1.6+-1.0 arcsec (a grid fit gives 2.8, exactly along the roll motion)'),
424:('STANDS','crowded field: simple aperture 3.5 and K2SFF 3.1 sigma, but 7.5 with pixel weights, 10 of 10 dips positive, at the star within 1.4 arcsec; every catalogued neighbour on the pixels is excluded'),
425:('STANDS','10 of 10 dips, both curves, at the star; stars at 4.2 and 9.7 arcsec excluded. Independent of a stronger UNLISTED clock (18.898 d)'),
426:('STANDS','8 of 8 dips, both curves, exactly at the star, no neighbour. A weak hint half a period away (1.8 sigma; in the simple aperture and K2SFF mostly one event at 2907.17) is within the noise'),
427:('STANDS','74 of 74 dips positive, nothing half a period away, no brightness wave at this period, at the star'),
428:('STANDS','faint star, among the weakest that pass: 5.1 sigma own (3.1 simple aperture), 4.8 K2SFF, 23 of 32 dips positive, nothing half a period away, at the star, all neighbours on the pixels excluded. Independent of a stronger UNLISTED clock (3.7598 d; 2 of 44 dips coincide and are cut out)'),
429:('STANDS','only 3 dips: 5.4 sigma own (3.7 simple aperture), 7.0 K2SFF, at the star, no neighbour. Independent of an UNLISTED clock (11.331 d)'),
430:('FALLS','not shown: 2.8 sigma in my best curve (1.4 to 2.9 with other trend models), 2.0 simple aperture, 2.0 K2SFF; 9 of 14 dips positive; odd and even dips differ by 3.1 sigma in K2SFF; noise clocks reach 81 percent of the depth. Deeper than about 170 ppm is excluded, a dip of 50 to 80 ppm is not'),
431:('FALLS','no dip shown: 2.2 sigma own, 2.6 simple aperture, 1.0 K2SFF; 13 of 173 other clocks are deeper. Anything deeper than about 310 ppm is excluded'),
432:('STANDS','11 of 11 dips, both curves. A second star 2.9 mag fainter sits 1.2 arcsec away and cannot be separated: if that one dims, its dips are about 1 percent deep. Independent of an UNLISTED clock (13.698 d)'),
433:('STANDS','3 of 3 dips, both curves agree (7.8 and 7.7 sigma), at the star'),
434:('STANDS','33 of 34 dips positive, both curves, nothing half a period away, at the star, no neighbour'),
435:('STANDS','6 of 6 dips, 7.4 sigma own (4.9 simple aperture), 5.7 K2SFF, at the star'),
436:('STANDS','25 of 25 dips positive, both curves, at the star, no neighbour. Independent of a stronger UNLISTED clock (5.2319 d). One dip (2184.06) is four times deeper than the others'),
437:('FALLS','no dip in either curve (1.0 sigma own, -0.2 K2SFF); 70 of 233 other clocks are deeper. Anything deeper than about 610 ppm is excluded'),
438:('STANDS','6 of 6 dips, both curves, at the star, no neighbour. Independent of an UNLISTED clock (2.6243 d). The dips get shallower through the campaign (first 4893+-514, last 2163+-493 ppm) and odd and even differ by 2.6 sigma (1.5 in K2SFF): worth a look, not enough to reject'),
439:('FALLS','dips are real and at the star, but this is a pair of stars: a second, shallower dip half a period away (461+-88 ppm against 873+-88; also in K2SFF, 4.4 sigma) and a 0.5 percent brightness wave with exactly the same 0.947 d period, as in a tidally locked pair. Gaia also sees an unresolved double (RUWE 11.4)'),
440:('STANDS','12 of 12 usable dips, both curves, exactly at the star, no neighbour. Independent of an UNLISTED clock (9.3212 d)'),
441:('STANDS','21 of 21 dips positive, 8.4 sigma own, 4.4 K2SFF. The star 5.8 arcsec east (1.4 mag fainter) is excluded (chi2 worse by 49). The lost light sits 3 to 7 arcsec south of the star (2 to 3 sigma), exactly along the roll motion, where Gaia has no star: taken as motion leftover'),
442:('STANDS','4 of 4 dips, both curves, at the star, no neighbour'),
}
NOPLACE={415,421,430,431,437}
rows=[];ext=[];dp=[]
for x in L.itertuples():
    c=P(f'col{x.no}.pkl'); h=P(f'half{x.no}.pkl')
    if x.no==410: w=P('wt410.pkl'); st,g,ev=w['s'],w['g'],w['ev']; R,eR,pr=0.7,1.0,0.26
    else: w=P(f'pl2_{x.no}.pkl'); st,g,ev=w['st'],w['g'],w['ev']; R,eR,pr=w['R'],w['eR'],w['p_r']
    e=max(st['err'],st['ferr']); fl=lambda q:max(q['err'],q['ferr']); s=c['sff']; a=c['own']; nb=[n for n in c['nb'] if n[1]<6.5]; nb=sorted(nb,key=lambda n:n[0])
    nt=', '.join(f'{n[0]} arcsec ({n[1]:+.1f} mag)' for n in nb[:6])+(f' and {len(nb)-6} more' if len(nb)>6 else '') if nb else 'none within 25 arcsec'
    v,why=V[x.no]; place=x.no not in NOPLACE
    rows.append(dict(no=x.no,epic=x.epic,period_d=x.period_d,campaigns=x.campaigns,n_dips=g['n'],n_positive=g['npos'],depth_own_ppm=round(st['depth']*1e6),err_own=round(e*1e6),sigma_own=round(st['depth']/e,1),depth_sff_ppm=round(s['depth']*1e6),sigma_sff=round(s['depth']/fl(s),1),deepest_other_ppm=round(st['deepest_other']*1e6),n_other=st['n_other'],odd_even_sigma=round(g['oe'],1),offset_arcsec=round(R,1) if place else '',offset_err=max(0.3,round(eR,1)) if place else '',neighbours=nt,verdict=v,reason=why))
    ex=EX.get(str(x.epic)); hw=h['weighted']; hs=h['sff']
    ext.append(dict(no=x.no,epic=x.epic,period_d=x.period_d,verdict=v,depth_simple_aperture_ppm=round(a['depth']*1e6),err_simple_aperture=round(fl(a)*1e6),sigma_simple_aperture=round(a['depth']/fl(a),1),err_sff=round(fl(s)*1e6),n_other_deeper=st['rankd'],half_phase_own_ppm=round(hw['half0']*1e6),half_phase_own_sigma=round(hw['half0']/hw['er'],1),half_phase_sff_sigma=round(hs['half0']/hs['er'],1),depth_per_campaign=' '.join(f"{k}:{q[0]*1e6:.0f}+-{q[1]*1e6:.0f}(n{q[2]})" for k,q in g['camp'].items()),chi2_single_dips=round(g['chi2']),odd_even_sff_sigma=round(s['oe'],1),p_offset=round(pr,3) if place else '',gaia_ruwe=round(c['ruwe'],2),gaia_G=round(c['G'],2),unlisted_clock_on_star_d=round(ex[0],4) if ex else ''))
    for cn,k,t,d,er,f in ev: dp.append(dict(no=x.no,cycle=int(k),time_bkjd=round(t,4),depth_ppm=round(d*1e6,1),err_ppm=round(er*1e6,1)))
d=pd.DataFrame(rows); d.to_csv(B+'verdicts.csv',index=False); pd.DataFrame(ext).to_csv(B+'verdicts_extra.csv',index=False); D=pd.DataFrame(dp).sort_values(['no','time_bkjd']); D.to_csv(B+'dips.csv',index=False)
print(d.verdict.value_counts().to_dict(),len(d),'lines',len(D),'dips'); print(d.drop(columns=['reason','neighbours']).to_string(index=False)); print('any empty',d.isna().sum().sum(),D.isna().sum().sum())
for v in ('STANDS','DOUBTFUL','FALLS'): print(v,list(d[d.verdict==v].no))
