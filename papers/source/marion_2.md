# The Marion Survey II: planet candidates around orange and sun-like stars watched by K2

Version 5, December 26, 2026 · Jason Peyton (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144))

Marion Survey, Long Beach, California · ogiebo@gmail.com

This version corrects the first four, posted on December 24 and 25. The candidates are the same. Volunteers had seen nine of them before us, and Section 4 names them. Marion-78 b and 81 b no longer count as new either, because others may have seen them too. Lists near the end say what changed.

## Abstract

We report 64 planet candidates around 58 stars, 53 of them new as far as we know. They come from the light that the Kepler space telescope recorded during its K2 mission. Of the stars, 49 are orange dwarfs and nine are more like the Sun. Nine already had planets or candidates that others had found. Of the candidates, 37 have radii of 1.6 Earth radii or less, so they may be solid rock. Two more measure about 1.5 but may only graze their stars, so their sizes are very uncertain. We searched 31,873 stars and kept only signals that show in two published versions of the light and again in our own measurement of the raw pixels, except at one very bright star. Volunteers had seen nine of the candidates before us, three of them probably. Two more are open: others had already pointed telescopes at their stars, so they may have seen the dips. A separate instance of the AI model that ran the search then measured every signal once more, without knowing which entries of its lists were false. It passed none of the 16 false signals that we had hidden there, and did not confirm nine of ours. We rate the evidence strong for nine candidates, fair for 20 and thin for 35. The most striking star is K2-116, a bright orange dwarf 163 light-years away with one known planet. We find three more signals there, with periods of 3.23, 4.01 and 5.62 days. If they are planets, all four are smaller than Venus. No candidate lies in a habitable zone, because K2 watched most stars for only 80 days, too short for the year of a mild planet around such stars. We add two larger candidates around red dwarfs from TESS, one of them with thin evidence. None of the candidates is confirmed.

## 1. Introduction

The first paper of the Marion Survey ([Peyton 2026a](#references)) listed planet candidates around red dwarfs, the smallest stars. This one moves up to larger stars: orange dwarfs, which have about 60% to 85% of the Sun’s width, and stars like the Sun itself. Orange dwarfs live longer than the Sun and flare less than red dwarfs, and several authors rate them among the best places to look for life ([Cuntz & Guinan 2016](https://arxiv.org/abs/1606.09580); [Arney 2019](https://arxiv.org/abs/2001.10458)).

K2 is the second life of the Kepler telescope. From 2014 to 2018 it watched one field after another along the ecliptic in 20 campaigns, most of them about 80 days long ([Howell et al. 2014](https://arxiv.org/abs/1402.5163)). About 30 published searches list planets or candidates from its light. The first paper still found new ones around red dwarfs, so we asked whether the same holds for larger stars. It does: the new candidates are mostly small, with weak signals that a single version of the light does not settle.

Names go on from the first paper. Marion-78 to Marion-116 are stars with at least one candidate of up to 1.85 Earth radii. Marion-G42 to Marion-G62 hold only larger ones, which probably carry a thick layer of gas.

## 2. Stars and light curves

**Two groups of stars.** We matched the target list of K2 with Gaia Data Release 3 and searched two groups.

- **Orange dwarfs.** Stars of about 0.6 to 0.9 solar masses, with temperatures between 4,000 and 5,400 K, down to magnitude 14.9 in the Kepler band: 15,824 stars. The border to the red dwarfs is not sharp. The first paper drew it by the width of the star, up to 0.63 Sun radii, and some of its largest red dwarfs are as hot as 4,200 K.
- **Sun-like stars.** All other dwarfs of 0.6 to 1.13 solar masses that are brighter than magnitude 13.2, and 736 stars of any kind for which others had reported planets and which we had not searched yet: 17,462 stars. Most of them resemble the Sun or are a little smaller. Some are orange dwarfs that the first selection had missed.

For 32,838 of these 33,286 stars there is a light curve, and 31,873 are quiet enough to show a small planet.

Star sizes, masses and temperatures come from the brightness in the infrared K band and the distance, with the table of dwarf stars by [Pecaut & Mamajek (2013)](https://arxiv.org/abs/1307.2657). We take an error of 4% for the radius. The sizes in the TESS Input Catalog are on average 3% larger.

**Light.** We used two published versions of the K2 light, EVEREST ([Luger et al. 2018](https://arxiv.org/abs/1702.05488)) and K2SFF ([Vanderburg & Johnson 2014](https://arxiv.org/abs/1408.3853)), and took out the slow changes of each star in the same way as in the first paper.

## 3. Search

The search is the one that we used for the larger red dwarfs of K2 in the first paper. It looks for box-shaped dips that repeat every 0.4 to 42 days, joins the campaigns of stars that were watched more than once, and divides the strength of each signal by the noise that the star itself shows on the same time scale. We kept signals with at least three dips and a score of 7 or more that show in both versions of the light.

Two signals of our list scored below 7, Marion-91 b (6.1) and Marion-105 b (5.3). We took them up because the second check had noticed them by itself.

**Known planets.** The search found 328 of the 388 planets with a K2 name and a period of up to 42 days around these stars. Many of the others are planets as large as Jupiter: our measure of noise takes their deep dips for a restless star. It also found 886 of the 1,490 signals that others list for these stars, a list that contains many weak or doubtful ones.

**Fake planets.** For each group we put 8,000 fake planets into the light of as many stars and searched again in the same way. Table 1 shows how many came back. The light had already been cleaned by the EVEREST and K2SFF programs, which can take away part of a real dip, so the true shares are a little lower.

**Table 1. Share of fake planets found.** Each planet crosses its star as seen from Earth.

| Stars | Radius (Earth = 1) | 0.5 to 2 days | 2 to 5 days | 5 to 10 days | 10 to 20 days | 20 to 35 days |
| --- | --- | --- | --- | --- | --- | --- |
| Orange dwarfs | 0.7 to 1.2 | 57% | 35% | 21% | 9% | 4% |
| Orange dwarfs | 1.2 to 1.6 | 90% | 83% | 61% | 44% | 29% |
| Orange dwarfs | 1.6 to 2.0 | 96% | 94% | 86% | 79% | 52% |
| Orange dwarfs | 2.0 to 2.8 | 96% | 94% | 95% | 95% | 60% |
| Sun-like stars | 0.8 to 1.2 | 70% | 42% | 27% | 18% | 7% |
| Sun-like stars | 1.2 to 1.6 | 92% | 85% | 65% | 60% | 28% |
| Sun-like stars | 1.6 to 2.0 | 97% | 93% | 91% | 85% | 53% |
| Sun-like stars | 2.0 to 2.8 | 94% | 94% | 95% | 88% | 62% |

**Noise.** We searched all light curves upside down, where every dip must be noise. Among stars without a known planet, the orange dwarfs gave four signals above our limit and the sun-like stars eleven. Ten of those eleven repeat every 0.4 to 2 days, and six of them within 1% of four or eight turns of the 5.9-hour rhythm in which the spacecraft drifted and fired its thrusters. None of our candidates has such a period. We also shuffled blocks of four days and searched again. That gave two signals above the limit for the orange dwarfs and one for the sun-like stars. So about 15 of the signals that pass the search should be noise. The raw pixels show no clear dip for 18 of them (Section 4), so most of that noise is already gone from our lists.

## 4. Vetting

123 of the signals stand on none of the lists of planets and candidates that we collected for the first paper. We tested each of them as we tested the K2 signals there. One of them, at 35.05 days on EPIC 212499991, is most likely a known planet of that star, listed with 34.885 days, so we do not count it.

- **Earlier reports.** We looked up every star on the ExoFOP site and in the tables of the NASA Exoplanet Archive, in the theses of [Georgieva (2018)](#references) and [Hidalgo Soto (2020)](#references), in the forum of Planet Hunters for campaigns 1 to 18, and in the full text of a dozen papers on K2 planets. For 31 signals on 28 stars we found an earlier report. They are in the appendix, with credit, and we do not count them. Nine of our candidates had been seen by volunteers as well. We learned of that only after we had numbered them, and of six of them (Marion-83 b, 89 b, 89 c, 111 b, G50 b and G55 b) only after version 3 of this paper. They keep their numbers, because the numbers are in use. But we do not count them as new, and the credit for seeing them first belongs to the volunteers:

  - **Marion-83 b:** volunteers of [Exoplanet Explorers](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/16631699). Nylfaen marked the signal as a transit on January 20, 2018, others followed, and ProtoJeb21 gave its year and size on February 5, with 9.769 days and 0.94 Earth radii.
  - **Marion-84 b, 84 c and 112 b:** probably ProtoJeb21, whose [forum post of April 2021](https://forum.kerbalspaceprogram.com/topic/201407-wip-kopernicus-1122-citizen-science-planet-pack/) lists the two stars with the number and kind of their planets, but without their periods. The list fits these three.
  - **Marion-89 b and c:** Vidar87, on [October 14, 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=758840), with 7.08 and 13.01 days.
  - **Marion-111 b:** volunteers of Exoplanet Explorers. The project had found a [signal with 15.009 days](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/8494204), half of our year, and shown it to them. JohnVSavage called it “possible” on April 6, 2017, and others followed. It is the same signal: folded at 15.009 days, with the dips of the known planet taken out, the EVEREST light shows a dip of 8.3σ at the time of ours and at most 4.1σ at any other. The volunteer zoo3hans had written [in February 2015](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH00008nt/#54e65dc5832cec729f0003d0) that this star seems to have at least two more signals besides the one of 18 days, without their periods. The year of 30.04 days is ours.
  - **Marion-G50 b:** Vidar87, on [January 12, 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/16714222), with 6.196 days, and others after that.
  - **Marion-G55 b:** maddendd, on [January 17, 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/16705021), with 10.679 days, and others after that.
- **Two open cases.** ExoFOP shows that others had looked at the stars of Marion-78 and Marion-81 before us, and it names no planet and no candidate there (Section 5). The other stars with such observations have a planet or candidate that others have listed, and that most likely explains them. For these two we know of no reason, so somebody may have seen their dips before us. We know of no report, but we do not count the two as new.
- **Skydex and Zenodo.** On December 24 we compared all 219 candidates of our three papers with the 2,395 entries of [Skydex](https://skydex.org), an open index of discoveries in astronomy, and with the titles and abstracts of about 21,000 works on Zenodo. None of them claims one of our signals.
- **Lists that we could not check.** del Alcázar et al. ([2021](https://doi.org/10.5281/zenodo.4728131)) found 220 new candidates in K2 data, most of them around faint low-mass stars. Their text names only one, EPIC 248828117, which is in our appendix too. As far as we know, the full list is not public, so some of our K2 candidates may be on it. Cao ([2026](https://doi.org/10.5281/zenodo.24233587)) has a catalog of 32,651 TESS signals, but its files are closed to readers. It may hold our two TESS candidates.
- **Raw pixels.** We measured the light again from the raw pixels of the telescope with our own program, which fits the dip together with the slow changes of the star and the roll of the spacecraft. We kept signals of 5σ or more. 18 signals failed here.
- **The right star.** We checked where in the image the light is lost, and whether any star that Gaia sees nearby could cause the dip. Two signals belong to other stars. For Marion-92 b and 106 b the pixels do not settle it (Section 5). One star, K2-116, is so bright that its image overflows. There our own measurement fails, for its known planet too, and we relied on the second check, which added up the overflowing columns.
- **Pairs of stars.** We compared odd and even dips, and looked for a second dip half a period later.
- **Second check.** A separate instance of the same AI model wrote and ran its own programs on the raw pixels. Its lists held 76 of our signals, and we had hidden 16 false signals and six known planets among them. It passed none of the false signals and five of the six planets. The sixth, K2-334 b, we had entered with a wrong transit time by mistake, and the checker turned it down. Of our own signals it passed 67, called six doubtful and turned down three. We dropped all of those nine.

**Evidence grades.** The grades follow the first paper. A candidate gets one point for each of these: 8.3σ or more in the EVEREST light, 7σ or more in our own pixels, dips in two campaigns or 10σ in both of these measurements, a pass in the second check, and 7σ or more in that check. Five points make the evidence strong, four fair, and three or fewer thin.

**A third version of the light.** We then looked at a version of the light that had played no part in the search: K2SC, made in Oxford with another method ([Aigrain et al. 2016](https://arxiv.org/abs/1603.09167)). It covers campaigns 3 to 8 and 10, and with them 27 of our 64 K2 signals. 21 of these 27 show in it at 4σ or more, and the dips are as deep as in our own light (the median ratio is 1.04). The other six are Marion-81 b (3.8σ), 91 b (3.4σ), 94 b (2.6σ), 109 b (1.9σ), 116 b (1.9σ) and 82 b (1.4σ). Of 648 random clocks that we tried on the same stars, 2% reach 4σ. This test has no part in the grades. Only at K2-116 did K2SC help us to choose and measure the candidates (Section 5).

**The odds of a false planet.** We ran TRICERATOPS ([Giacalone et al. 2021](https://arxiv.org/abs/2002.00691)) on every candidate, as in the first paper. It weighs a planet of the star against pairs of eclipsing stars and against planets of a hidden companion. Table 3 gives the result. The typical odds are 8%. They run from 2% (Marion-G51 b) to 41% (Marion-98 b). In most cases the risk is a real but larger planet that circles an unseen companion. Added up, the odds make one pair of eclipsing stars among the 66 candidates. The odds do not include noise, and they are less reliable for weak signals.

## 5. The candidates

Tables 2 and 3 list all 66 candidates, the two from TESS included. Of the 64 from K2, 37 have radii of 1.6 Earth radii or less, four lie between 1.6 and 1.85, and 21 are larger. Two more, Marion-98 b and Marion-112 b, measure about 1.5, but they may only graze their stars and could be much larger. The total of 119 small candidates that we give on GitHub counts these two as well. Four circle their star in less than a day. Four stars have two of our candidates each, and K2-116 has three. The five smallest, Marion-105 d, Marion-105 b, Marion-78 b, Marion-105 c and Marion-109 b, measure 0.60 to 0.72 Earth radii. The longest year is that of Marion-G47 b, 39.5 days. The mildest planet, Marion-111 b, gets 3.7 times as much light as Earth. Venus gets 1.9 times.

**Table 2. Positions and timing.** Magnitudes are in the Kepler band for EPIC stars and in the TESS band for TIC stars. Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Positions are for epoch 2016 (EPIC stars) and 2000 (TIC stars). The last column counts the transits with usable light: in the search for TIC stars, in the raw pixels for EPIC stars.

| Name | Star | RA (°) | Dec (°) | Mag | Period (days) | Mid-transit (BJD − 2,450,000) | Transits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-78 b | EPIC 212744475 | 204.5267 | −7.1309 | 11.5 | 0.626379(49) | 8213.0295(14) | 106 |
| Marion-79 b | EPIC 212489509 | 201.7163 | −12.9593 | 14.4 | 1.7667050(77) | 7290.6505(28) | 83 |
| Marion-80 b | EPIC 212088895 | 127.7288 | 21.8057 | 13.8 | 10.344398(67) | 7204.0356(46) | 13 |
| Marion-81 b | EPIC 212004162 | 124.3921 | 20.3242 | 12.3 | 7.885883(44) | 7203.4059(35) | 17 |
| Marion-82 b | EPIC 229112273 | 190.0513 | 1.0957 | 12.3 | 5.06685(52) | 7623.5532(21) | 11 |
| Marion-83 b | EPIC 248604454 | 160.6707 | 5.9854 | 13.4 | 9.7688(13) | 7953.1098(35) | 8 |
| Marion-84 b | EPIC 251329823 | 140.0471 | 19.3641 | 12.4 | 1.58545(17) | 8136.4669(24) | 48 |
| Marion-84 c | EPIC 251329823 | 140.0471 | 19.3641 | 12.4 | 2.50775(21) | 8137.0406(18) | 30 |
| Marion-85 b | EPIC 249361250 | 229.7843 | −23.5687 | 14.5 | 12.2753(20) | 8037.9390(38) | 7 |
| Marion-85 c | EPIC 249361250 | 229.7843 | −23.5687 | 14.5 | 17.8652(37) | 8027.5835(54) | 5 |
| Marion-86 b | EPIC 201609722 | 165.8541 | 2.1945 | 12.1 | 23.4284(33) | 7960.436(4) | 4 |
| Marion-87 b | EPIC 248783066 | 154.7620 | 10.2746 | 12.8 | 0.467202(47) | 7945.6925(26) | 167 |
| Marion-88 b | EPIC 245953702 | 353.2296 | −10.7382 | 11.1 | 10.8329(21) | 7768.1238(56) | 6 |
| Marion-89 b | EPIC 212526681 | 202.5926 | −12.1691 | 14.3 | 7.0853(20) | 7258.0451(46) | 11 |
| Marion-89 c | EPIC 212526681 | 202.5926 | −12.1691 | 14.3 | 13.0162(22) | 7256.0704(42) | 6 |
| Marion-90 b | EPIC 251282639 | 140.2870 | 14.7200 | 10.6 | 8.18024(81) | 8134.5980(21) | 9 |
| Marion-91 b | EPIC 212065078 | 131.4917 | 21.3671 | 11.2 | 3.649094(15) | 7200.1508(24) | 34 |
| Marion-92 b | EPIC 212152114 | 126.5713 | 23.0785 | 11.8 | 2.905009(19) | 7203.9722(46) | 44 |
| Marion-93 b | EPIC 201706324 | 165.4125 | 3.7454 | 14.0 | 19.0026(46) | 7949.5807(54) | 4 |
| Marion-94 b | EPIC 201303943 | 182.3181 | −2.3923 | 12.6 | 15.7134(29) | 7620.8626(36) | 4 |
| Marion-95 b | EPIC 249712509 | 237.7673 | −19.0656 | 12.7 | 9.1049(14) | 8027.1456(36) | 10 |
| Marion-96 b | EPIC 212704830 | 211.4358 | −8.1392 | 14.5 | 0.815564(84) | 7256.8604(21) | 96 |
| Marion-97 b | EPIC 212436994 | 204.0783 | −14.0861 | 12.5 | 4.10866(99) | 8215.130(5) | 16 |
| Marion-98 b | EPIC 206437226 | 339.8890 | −6.0143 | 11.7 | 1.090857(89) | 7012.2738(16) | 60 |
| Marion-99 b | EPIC 212881943 | 204.0925 | −2.6579 | 12.2 | 2.30889(37) | 8213.2560(29) | 29 |
| Marion-100 b | EPIC 212106811 | 131.5149 | 22.1553 | 13.0 | 2.35065(45) | 8276.2452(27) | 22 |
| Marion-101 b | EPIC 220290988 | 16.2916 | 2.4446 | 13.9 | 2.92734(43) | 7435.7403(38) | 25 |
| Marion-102 b | EPIC 201194838 | 181.0361 | −4.2221 | 12.5 | 3.70481(73) | 7622.9662(32) | 15 |
| Marion-103 b | EPIC 220360603 | 18.1037 | 3.9136 | 13.4 | 0.64162(16) | 7432.3011(46) | 118 |
| Marion-104 b | EPIC 246414707 | 348.8278 | −0.5411 | 12.9 | 3.9173(4) | 7776.5492(23) | 19 |
| Marion-105 b | EPIC 206119924 | 336.1524 | −11.5793 | 10.3 | 3.22882(78) | 7013.3353(44) | 22 |
| Marion-105 c | EPIC 206119924 | 336.1524 | −11.5793 | 10.3 | 4.00505(65) | 7011.1683(31) | 17 |
| Marion-105 d | EPIC 206119924 | 336.1524 | −11.5793 | 10.3 | 5.6184(12) | 7011.8725(37) | 13 |
| Marion-106 b | EPIC 212306578 | 203.3901 | −17.3327 | 13.1 | 6.9834(21) | 7258.7330(65) | 11 |
| Marion-107 b | EPIC 212435220 | 209.2170 | −14.1225 | 13.1 | 6.1026(15) | 7258.8299(55) | 13 |
| Marion-108 b | EPIC 201713915 | 173.2491 | 3.8767 | 11.8 | 5.2157(12) | 6853.7527(42) | 15 |
| Marion-109 b | EPIC 216750730 | 283.3759 | −21.7913 | 12.3 | 4.9380(16) | 7345.3995(78) | 15 |
| Marion-110 b | EPIC 228851078 | 186.5365 | −4.6473 | 12.8 | 3.26802(94) | 7624.2274(51) | 17 |
| Marion-111 b | EPIC 201855371 | 178.3297 | 6.4123 | 13.0 | 30.0366(53) | 6851.2930(57) | 3 |
| Marion-112 b | EPIC 211765695 | 130.1631 | 16.8292 | 14.9 | 2.6080(5) | 8133.6326(37) | 30 |
| Marion-113 b | EPIC 248428558 | 159.0501 | 0.6781 | 14.6 | 1.36631(23) | 7945.7643(38) | 58 |
| Marion-114 b | EPIC 201751339 | 168.1375 | 4.5061 | 13.0 | 1.51579(26) | 6849.5626(45) | 49 |
| Marion-115 b | EPIC 211326359 | 133.0792 | 10.3772 | 13.5 | 19.49421(19) | 7208.7056(73) | 7 |
| Marion-116 b | EPIC 228831028 | 189.5846 | −5.4871 | 14.2 | 2.94507(66) | 7624.056(4) | 19 |
| Marion-G42 b | TIC 197793664 | 51.9297 | −54.4809 | 14.6 | 3.133410(7) | 9453.3432(23) | 69 |
| Marion-G43 b | TIC 46313382 | 83.0958 | −15.2281 | 14.0 | 3.438658(12) | 10359.4092(38) | 46 |
| Marion-G44 b | EPIC 246506680 | 351.2606 | 2.2937 | 13.5 | 11.38167(97) | 7781.2089(16) | 7 |
| Marion-G45 b | EPIC 201542987 | 176.0242 | 1.1830 | 13.9 | 19.7052(25) | 6865.6262(33) | 4 |
| Marion-G46 b | EPIC 211520739 | 130.6393 | 13.4314 | 14.6 | 17.10892(16) | 8105.8026(71) | 9 |
| Marion-G47 b | EPIC 211435959 | 130.8179 | 12.1850 | 12.4 | 39.5156(23) | 8163.2269(49) | 3 |
| Marion-G48 b | EPIC 249624527 | 230.9878 | −20.2005 | 13.7 | 33.5356(72) | 8024.292(5) | 3 |
| Marion-G49 b | EPIC 212529064 | 199.2342 | −12.1186 | 14.3 | 16.5457(29) | 8214.9888(32) | 4 |
| Marion-G50 b | EPIC 246270904 | 355.5083 | −3.6506 | 15.7 | 6.19948(85) | 7779.3372(28) | 12 |
| Marion-G51 b | EPIC 246691190 | 74.4798 | 14.4610 | 14.8 | 9.7669(18) | 7861.2421(35) | 9 |
| Marion-G52 b | EPIC 248618798 | 159.6503 | 6.3492 | 12.9 | 16.2492(28) | 7938.3577(45) | 5 |
| Marion-G53 b | EPIC 212717592 | 205.4871 | −7.8246 | 14.7 | 10.9340(24) | 7261.5728(59) | 8 |
| Marion-G53 c | EPIC 212717592 | 205.4871 | −7.8246 | 14.7 | 21.124(6) | 7254.7496(48) | 3 |
| Marion-G54 b | EPIC 228726674 | 182.1156 | −10.0252 | 13.8 | 6.43274(73) | 7623.1282(22) | 8 |
| Marion-G55 b | EPIC 246112708 | 344.9175 | −6.8607 | 13.5 | 10.6774(11) | 7784.5257(25) | 7 |
| Marion-G56 b | EPIC 247415568 | 69.3447 | 21.5224 | 13.1 | 6.57973(53) | 7861.4508(20) | 13 |
| Marion-G57 b | EPIC 251379186 | 138.1682 | 23.3947 | 14.2 | 15.9785(52) | 8143.0831(66) | 5 |
| Marion-G58 b | EPIC 247562358 | 71.6845 | 22.6741 | 15.3 | 7.7477(9) | 7857.6832(24) | 10 |
| Marion-G59 b | EPIC 248859334 | 157.4732 | 12.1422 | 14.5 | 16.3185(35) | 7951.9651(53) | 5 |
| Marion-G60 b | EPIC 248479745 | 156.7088 | 2.4838 | 14.5 | 17.0001(54) | 7947.629(6) | 5 |
| Marion-G61 b | EPIC 246131569 | 350.1447 | −6.4550 | 14.8 | 20.789(6) | 7795.3749(86) | 4 |
| Marion-G62 b | EPIC 201658195 | 176.0566 | 2.9459 | 14.6 | 18.9274(28) | 6851.1226(42) | 5 |

**Table 3. Stars and planets.** Star radii and masses are in units of the Sun, planet radii in units of Earth, and light in units of what Earth gets from the Sun. The errors of the planet radii include 4% for the star. Depth is the square of the radius ratio for K2 stars and the measured dip for the two TESS stars. Marion-98 b, 112 b, G52 b, G56 b and G58 b may only graze their stars. By the middle values of the fits, G56 b and G58 b do. The radii of all five are middle values. Except for G52 b they have wide errors, and the planets could be much larger. Their dips are also shallower than the depths in the table: averaged over the transit, K2 saw 0.03% for Marion-112 b and G52 b, 0.02% for G56 b, 0.07% for G58 b and 0.01% for 98 b.

| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (%) | Length (h) | Planet radius | Light | Evidence | Odds false |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-78 b | 66.3 | 0.64 | 0.66 | 4,170 | 0.008 | 1.0 | 0.62 +0.06 −0.06 | 727 | strong | 9% |
| Marion-79 b | 376 | 0.72 | 0.74 | 4,670 | 0.032 | 1.4 | 1.42 +0.12 −0.14 | 334 | strong | 12% |
| Marion-80 b | 340 | 0.74 | 0.77 | 4,760 | 0.031 | 3.2 | 1.42 +0.09 −0.08 | 35 | strong | 6% |
| Marion-81 b | 230 | 0.84 | 0.89 | 5,340 | 0.015 | 3.0 | 1.12 +0.07 −0.07 | 93 | strong | 7% |
| Marion-82 b | 201 | 0.79 | 0.84 | 5,140 | 0.041 | 1.3 | 1.74 +0.20 −0.19 | 132 | fair | 21% |
| Marion-83 b | 220 | 0.71 | 0.72 | 4,550 | 0.035 | 2.6 | 1.44 +0.11 −0.12 | 30 | fair | 16% |
| Marion-84 b | 192 | 0.78 | 0.82 | 5,080 | 0.013 | 1.6 | 0.96 +0.09 −0.08 | 591 | fair | 11% |
| Marion-84 c | 192 | 0.78 | 0.82 | 5,080 | 0.027 | 1.3 | 1.40 +0.14 −0.13 | 321 | thin | 21% |
| Marion-85 b | 306 | 0.69 | 0.70 | 4,410 | 0.064 | 3.3 | 1.92 +0.12 −0.12 | 19 | fair | 4% |
| Marion-85 c | 306 | 0.69 | 0.70 | 4,410 | 0.052 | 3.7 | 1.73 +0.13 −0.12 | 12 | thin | 6% |
| Marion-86 b | 96.1 | 0.65 | 0.66 | 4,180 | 0.037 | 3.5 | 1.36 +0.09 −0.10 | 5.9 | fair | 9% |
| Marion-87 b | 285 | 0.85 | 0.90 | 5,370 | 0.008 | 1.1 | 0.82 +0.12 −0.08 | 4194 | fair | 14% |
| Marion-88 b | 226 | 1.10 | 1.06 | 5,920 | 0.012 | 4.2 | 1.31 +0.08 −0.08 | 140 | fair | 4% |
| Marion-89 b | 295 | 0.68 | 0.69 | 4,350 | 0.039 | 2.7 | 1.47 +0.10 −0.10 | 37 | fair | 6% |
| Marion-89 c | 295 | 0.68 | 0.69 | 4,350 | 0.045 | 3.1 | 1.58 +0.13 −0.13 | 16 | thin | 7% |
| Marion-90 b | 111 | 0.86 | 0.90 | 5,380 | 0.018 | 1.6 | 1.26 +0.13 −0.11 | 94 | fair | 40% |
| Marion-91 b | 108 | 0.74 | 0.77 | 4,760 | 0.011 | 1.3 | 0.85 +0.09 −0.07 | 142 | fair | 36% |
| Marion-92 b | 267 | 0.98 | 0.98 | 5,670 | 0.009 | 2.0 | 1.01 +0.14 −0.14 | 574 | fair | 25% |
| Marion-93 b | 192 | 0.65 | 0.66 | 4,190 | 0.057 | 3.3 | 1.69 +0.16 −0.15 | 7.9 | fair | 6% |
| Marion-94 b | 117 | 0.66 | 0.67 | 4,240 | 0.035 | 2.0 | 1.33 +0.14 −0.12 | 11 | fair | 28% |
| Marion-95 b | 327 | 1.00 | 0.99 | 5,710 | 0.022 | 3.0 | 1.60 +0.12 −0.13 | 132 | thin | 10% |
| Marion-96 b | 269 | 0.65 | 0.67 | 4,220 | 0.032 | 1.1 | 1.27 +0.19 −0.14 | 544 | thin | 11% |
| Marion-97 b | 230 | 0.78 | 0.81 | 5,060 | 0.015 | 2.4 | 1.02 +0.09 −0.09 | 162 | thin | 6% |
| Marion-98 b | 172 | 0.80 | 0.86 | 5,170 | 0.030 | 0.5 | 1.50 +1.45 −0.51 | 1049 | thin | 41% |
| Marion-99 b | 358 | 1.05 | 1.02 | 5,830 | 0.016 | 1.4 | 1.45 +0.19 −0.17 | 961 | thin | 20% |
| Marion-100 b | 277 | 0.79 | 0.83 | 5,120 | 0.018 | 2.0 | 1.15 +0.07 −0.07 | 363 | thin | 7% |
| Marion-101 b | 443 | 0.83 | 0.89 | 5,330 | 0.022 | 2.1 | 1.35 +0.12 −0.11 | 340 | thin | 10% |
| Marion-102 b | 416 | 1.14 | 1.08 | 5,990 | 0.014 | 2.9 | 1.47 +0.10 −0.10 | 653 | thin | 4% |
| Marion-103 b | 263 | 0.74 | 0.76 | 4,760 | 0.008 | 1.2 | 0.73 +0.08 −0.07 | 1435 | thin | 6% |
| Marion-104 b | 207 | 0.74 | 0.77 | 4,770 | 0.027 | 1.7 | 1.33 +0.11 −0.12 | 131 | thin | 16% |
| Marion-105 b | 49.9 | 0.70 | 0.70 | 4,450 | 0.006 | 1.6 | 0.61 +0.09 −0.07 | 121 | thin | 18% |
| Marion-105 c | 49.9 | 0.70 | 0.70 | 4,450 | 0.007 | 2.2 | 0.66 +0.05 −0.05 | 91 | thin | 4% |
| Marion-105 d | 49.9 | 0.70 | 0.70 | 4,450 | 0.006 | 2.4 | 0.60 +0.05 −0.05 | 58 | thin | 5% |
| Marion-106 b | 380 | 0.85 | 0.90 | 5,360 | 0.028 | 3.0 | 1.54 +0.13 −0.13 | 112 | thin | 7% |
| Marion-107 b | 513 | 1.03 | 1.01 | 5,810 | 0.020 | 2.3 | 1.57 +0.21 −0.24 | 253 | thin | 15% |
| Marion-108 b | 247 | 0.97 | 0.98 | 5,640 | 0.006 | 3.0 | 0.84 +0.06 −0.06 | 249 | thin | 6% |
| Marion-109 b | 150 | 0.75 | 0.77 | 4,780 | 0.008 | 2.3 | 0.72 +0.08 −0.08 | 96 | thin | 19% |
| Marion-110 b | 267 | 0.81 | 0.88 | 5,250 | 0.014 | 2.3 | 1.04 +0.07 −0.07 | 264 | thin | 8% |
| Marion-111 b | 124 | 0.63 | 0.63 | 4,070 | 0.057 | 3.8 | 1.64 +0.16 −0.15 | 3.7 | thin | 9% |
| Marion-112 b | 271 | 0.64 | 0.66 | 4,170 | 0.046 | 1.0 | 1.50 +1.57 −0.44 | 108 | thin | 36% |
| Marion-113 b | 307 | 0.66 | 0.67 | 4,230 | 0.039 | 1.5 | 1.41 +0.14 −0.14 | 277 | thin | 7% |
| Marion-114 b | 233 | 0.75 | 0.78 | 4,820 | 0.009 | 1.6 | 0.80 +0.08 −0.08 | 488 | thin | 8% |
| Marion-115 b | 158 | 0.63 | 0.64 | 4,120 | 0.044 | 2.1 | 1.45 +0.25 −0.25 | 6.9 | thin | 26% |
| Marion-116 b | 326 | 0.71 | 0.72 | 4,560 | 0.029 | 1.5 | 1.31 +0.27 −0.22 | 151 | thin | 26% |
| Marion-G42 b | 94.9 | 0.29 | 0.27 | 3,210 | 0.500 | 0.9 | 2.45 +0.41 −0.27 | 11 | strong | 9% |
| Marion-G43 b | 82.8 | 0.33 | 0.31 | 3,270 | 0.356 | 1.4 | 2.03 +0.17 −0.17 | 12 | thin | 7% |
| Marion-G44 b | 209 | 0.69 | 0.70 | 4,400 | 0.106 | 2.1 | 2.46 +0.14 −0.13 | 21 | strong | 5% |
| Marion-G45 b | 386 | 0.76 | 0.78 | 4,840 | 0.061 | 3.7 | 2.03 +0.12 −0.12 | 16 | strong | 5% |
| Marion-G46 b | 502 | 0.74 | 0.76 | 4,730 | 0.079 | 2.1 | 2.26 +0.28 −0.24 | 17 | strong | 8% |
| Marion-G47 b | 410 | 1.12 | 1.07 | 5,960 | 0.031 | 6.8 | 2.14 +0.11 −0.10 | 26 | strong | 3% |
| Marion-G48 b | 305 | 0.74 | 0.76 | 4,750 | 0.087 | 2.6 | 2.38 +0.32 −0.26 | 7.3 | strong | 9% |
| Marion-G49 b | 295 | 0.67 | 0.69 | 4,320 | 0.121 | 2.7 | 2.56 +0.17 −0.16 | 11 | fair | 3% |
| Marion-G50 b | 478 | 0.67 | 0.69 | 4,320 | 0.139 | 2.1 | 2.73 +0.22 −0.25 | 42 | fair | 4% |
| Marion-G51 b | 360 | 0.71 | 0.72 | 4,560 | 0.141 | 2.7 | 2.91 +0.23 −0.23 | 30 | fair | 2% |
| Marion-G52 b | 396 | 0.93 | 0.95 | 5,560 | 0.048 | 1.8 | 2.23 +0.36 −0.47 | 49 | fair | 16% |
| Marion-G53 b | 499 | 0.75 | 0.78 | 4,830 | 0.051 | 3.0 | 1.86 +0.16 −0.16 | 35 | fair | 6% |
| Marion-G53 c | 499 | 0.75 | 0.78 | 4,830 | 0.091 | 3.5 | 2.49 +0.21 −0.21 | 15 | fair | 2% |
| Marion-G54 b | 213 | 0.67 | 0.69 | 4,280 | 0.123 | 1.3 | 2.55 +0.61 −0.33 | 38 | fair | 13% |
| Marion-G55 b | 236 | 0.69 | 0.70 | 4,410 | 0.083 | 2.9 | 2.19 +0.13 −0.13 | 23 | thin | 6% |
| Marion-G56 b | 240 | 0.77 | 0.80 | 4,980 | 0.135 | 0.8 | 3.09 +3.87 −1.21 | 81 | thin | 23% |
| Marion-G57 b | 398 | 0.77 | 0.80 | 4,990 | 0.059 | 3.8 | 2.04 +0.15 −0.16 | 25 | thin | 4% |
| Marion-G58 b | 304 | 0.64 | 0.66 | 4,160 | 0.884 | 0.9 | 6.62 +8.77 −3.52 | 25 | thin | 37% |
| Marion-G59 b | 349 | 0.70 | 0.70 | 4,440 | 0.067 | 3.4 | 1.98 +0.18 −0.16 | 14 | thin | 4% |
| Marion-G60 b | 423 | 0.73 | 0.75 | 4,670 | 0.087 | 3.7 | 2.33 +0.20 −0.18 | 16 | thin | 2% |
| Marion-G61 b | 536 | 0.75 | 0.77 | 4,780 | 0.079 | 4.1 | 2.28 +0.18 −0.18 | 14 | thin | 3% |
| Marion-G62 b | 264 | 0.64 | 0.65 | 4,160 | 0.071 | 2.4 | 1.86 +0.21 −0.19 | 7.6 | thin | 19% |

![Folded transits of the candidates with small planets](../../figures/paper_2_figure_1a_transits_small.png){width=6.6in}

![Folded transits of the larger candidates](../../figures/paper_2_figure_1b_transits_larger.png){width=6.6in}

**Figure 1.** Light of each star around the predicted transit, with all transits folded together. Each panel gives the name without “Marion-” and the period in days. Points are averages with their uncertainty. The red line is the fitted transit. Time is in units of the transit length and light in units of the fitted depth, so that all candidates can be compared.

![Planet radius against period](../../figures/paper_2_figure_2_radius_and_period.png){width=6.6in}

**Figure 2.** Planet radius against period. Orange circles are the candidates around orange dwarfs and blue diamonds those around sun-like stars. Filled marks have strong evidence, pale ones fair and white ones thin. Arrows mark planets that could be wider than shown. Gray dots are the named K2 planets around the stars of the two groups, except six that lie outside the frame. The dashed line marks 1.6 Earth radii.

**Sizes.** The depths come from our own light curves of the raw pixels, those of K2-116 aside. In the published EVEREST light the dips of our K2 candidates are 14% shallower in the median, which would make the planets 7% smaller. Part of the gap may come from EVEREST, which can eat into faint dips and does not take off the light of neighbor stars. Part of it may be luck, because a signal also had to pass a limit in our own light.

**Stars shared with others.** Nine of the stars have planets or candidates that others found first, at other periods: Marion-105 is K2-116, with a planet at 4.66 days ([Vanderburg et al. 2016](https://arxiv.org/abs/1511.07820); Dressing et al. 2017), and Marion-111 is K2-17, with one at 17.97 days ([Foreman-Mackey et al. 2015](https://arxiv.org/abs/1502.04715); validated by Montet et al. 2015). Marion-84 has candidates at 0.889 days (Dattilo et al. 2019) and 11.57 days ([Lafarga et al. 2026](https://arxiv.org/abs/2603.22597)), Marion-88 at 4.26 days and Marion-95 at 3.44 days (both Dattilo et al. 2019), Marion-101 at 10.55 days ([Vidar87, April 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7639134); Kruse et al. 2019), Marion-112 at 7.56 days (Dattilo et al. 2019; [Zink et al. 2021](https://arxiv.org/abs/2109.02675)) and 25.43 days (Zink et al. 2021), Marion-G50 at 3.99 days ([Dolorous_Edd, August 2017](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ie0/#59819cba61ec367dbe00070a); [Zink et al. 2019](https://arxiv.org/abs/1903.00474); Dattilo et al. 2019), and Marion-G58 at 3.09 days ([Vidar87, October 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/434781?comment=751057); Dattilo et al. 2019; Zink et al. 2021).

**Notes on single stars.**

- **Marion-78 b** has 0.62 Earth radii and circles its star in 15 hours. The star is 216 light-years away and has a magnitude of 11.5. The NASA archive lists only 23 planets that small. Gaia finds the position of the star restless (RUWE 2.3). An unseen companion is possible, and the planet would then be larger. ExoFOP has sharp images of this star of June 2019, from the WIYN telescope, but no planet and no candidate. So somebody may have seen the dips before us, and Marion-78 b does not count as new.
- **Marion-81 b** has a fainter star at 1.4″, 3.8 magnitudes below its own. If the planet circled that star, it would be several times larger than we say. ExoFOP has a spectrum of November 2018 and sharp images of November 2019, but no planet and no candidate. So here, too, somebody may have been first. We know of no report, but we no longer count it as new.
- **Marion-84 b** and **c** (0.96 and 1.40 Earth radii) share their star with two candidates that others found, at 0.889 days (Dattilo et al. 2019) and 11.57 days (Lafarga et al. 2026). All four would circle closer than Mercury does to the Sun.
- **Marion-86 b** has an orange dwarf 313 light-years away as its star. We measured four transits with flat bottoms.
- **Marion-90 b** circles the second-brightest star of the list (magnitude 10.6).
- **Marion-91 b** is weaker in the search than our limit (6.1), but both checks of the raw pixels show it clearly. A second signal of this star, at 1.63 days, has a shallower dip half way and is set aside.
- **Marion-92 b** has a star 20″ away that is only a tenth as bright. It would have to dim by about 0.1% to make the dips, and the raw pixels do not rule that out.
- **Marion-96 b** and **Marion-107 b** are weak in K2SFF when the second checker measures them there, at 1.8σ and 1.4σ. EVEREST shows them at 7.7σ and 7.1σ, and our own light at 7.0σ and 6.8σ.
- **Marion-98 b** may be something other than a planet. The lost light lies 4.1″ ± 1.3″ beside the star, where Gaia sees nothing, and its odd and even dips differ a little. The star is also on a list of 872,720 stars by [Kostov et al. (2025)](https://arxiv.org/abs/2506.05631), whose program saw dips in their TESS light that look like eclipses. The list gives no periods and was not checked, and its authors expect that most of its stars are not eclipsing pairs. We searched NASA’s TESS light of 2021 and 2023 for deep dips that repeat and found none. Dips of 0.2% would have stood out at periods of one to four days, and at the period of our signal even dips of 0.1%. The doubt about the place of the lost light stays.
- **Marion-99.** Something massive pulls on this one, most likely a second star. Gaia DR4 sees it speed up sideways, at 29σ, by 0.23 km/s in a year. A star within about 30 times the distance from Earth to the Sun would do that. The planet could circle either of the two, and if the second star gives light, the planet is larger than we say.
- **Marion-99 b** may have a neighbor planet. The second check passed a further signal of this star at 6.85 days, but it reaches only 4σ in our own pixels, so we leave it out.
- **Marion-103 b** was in the training set that Dattilo et al. (2019) made for their program. They had labeled this signal junk, which means neither a planet nor a pair of stars.
- **Marion-105 b**, **c** and **d** join the known planet of K2-116. The next section is about them.
- **Marion-106 b** has a brighter companion 7.8″ away that puts most of the light into our aperture. We corrected the depth for that. But the companion would only have to dim by 0.005% to make the dips, and neither the raw pixels nor Gaia can tell which of the two it is. The planet may circle that star. Then it would be smaller.
- **Marion-110 b** belongs to a close pair of stars, 0.5″ apart, of which the second is 3.4 magnitudes fainter. The planet could circle either. The position of the star is very restless (RUWE 5.8).
- **Marion-111 b** would be a second planet of K2-17, whose planet b has a year of 17.97 days. We have only three transits. In EVEREST they agree with each other, but they are only 0.038% deep. In our own light they are deeper and differ, with 0.09%, 0.04% and 0.07%. With the EVEREST depth the planet would have 1.3 Earth radii instead of 1.6. Volunteers of Exoplanet Explorers had marked it before us, with 15.009 days, half of our year (Section 4). One of them, shutcheon, called it noise. Half way between our dips, EVEREST shows 0.009% ± 0.003% in the mean, against 0.033% at our dips. So equal dips every 15 days do not fit. But a shallow dip half way may be there, and a pair of stars could make that.
- **Marion-112 b** has odd and even dips that may differ (2σ to 3σ). Its year could be 5.2 days, or two stars eclipse each other.
- **Marion-114 b** is weak, and in our images the lost light sits 4.0″ ± 1.2″ west of the star. No other star that Gaia sees is there.
- **Marion-115 b** shows in two campaigns in our light and in EVEREST, but K2SFF sees nothing in the second one.
- **Marion-116 b** is the weakest candidate that passed the second check. Its period is within 0.2% of 12 turns of the 5.9-hour rhythm of the thrusters.
- **Marion-G44 b** and **Marion-79 b** have stars for which Gaia finds a restless position (RUWE of 1.7 and 1.6). An unseen companion is possible, and the planets would then be larger.
- **Marion-G47 b** has the longest year of the list, and only three transits in two campaigns.

**K2-116: four planets smaller than Venus?** K2-116 (EPIC 206119924, BD−12 6259) is an orange dwarf 163 light-years away and the brightest star of our list. One planet was known: K2-116 b has a year of 4.66 days and 0.69 Earth radii ([Dressing et al. 2017](https://arxiv.org/abs/1703.07416)). We find three more signals, at 3.23, 4.01 and 5.62 days. They would be planets of 0.61, 0.66 and 0.60 Earth radii. For these sizes we took the mean depth in four versions of the light: EVEREST, K2SFF, K2SC and the light of the second check. EVEREST alone, which can swallow part of so small a dip, gives 0.44, 0.55 and 0.59. Measured in the same way, the known planet comes out at 0.71.

Each of these dips takes away less than 0.01% of the light. Our own measurement of the raw pixels hardly shows them, or the known planet, because the image overflows. So we tested them further.

- **Second check.** The second checker had noticed two of the three by itself, in its own light curve from the raw pixels. We sent them back with false entries mixed in. It passed the real ones, turned down the false ones, and measured the three signals at 7.4σ to 7.6σ.
- **Third version of the light.** We searched the K2SC light of the star blind, for every period from 0.4 to 42 days. Its four strongest periods are the known planet and our three signals (Figure 3).
- **Room for four orbits.** If the planets are rocky, the orbits of neighbors lie 11 to 17 mutual Hill radii apart. We followed 24 versions of the system for 10 million orbits with the program REBOUND ([Rein & Liu 2012](https://arxiv.org/abs/1110.4876)). All 16 versions that started with eccentricities of up to 0.02 kept their orbits, half of them with three times the likely masses. With eccentricities of up to 0.04, five of eight broke up. So four planets can live there if their orbits are nearly circular.

The years follow each other at ratios of 1.24, 1.16 and 1.21. The best-known star of this kind is Kepler-444, whose five planets all lie between Mercury and Venus in size ([Campante et al. 2015](https://arxiv.org/abs/1501.06227)). Several signals at one star also support each other, because pairs of eclipsing stars rarely come in groups ([Lissauer et al. 2012](https://arxiv.org/abs/1201.5424)). The odds in Table 3 leave that out.

The evidence grades stay thin, since K2 watched the star only once and its image overflows. All versions of the light also rest on the same photons. Before another telescope has seen these dips, nobody can call the system confirmed, and that takes a telescope in space.

![Search strength and folded dips of K2-116](../../figures/paper_2_figure_3_k2-116.png){width=6.6in}

**Figure 3.** The star K2-116. **a**, strength of the best repeating dip at each period in the K2SC light, with nothing cut out. The dashed line marks the strongest signal of the same light turned upside down. **b**, light around the predicted transits of the known planet and the three candidates, folded, in three versions of the light. The dips of the other three are cut out in each panel. The red lines are fitted transits.

## 6. Two larger candidates from TESS, and a batch without finds

After the first paper was finished we searched two more batches of 4,000 red dwarfs each in the TESS light.

- **Marion-G42 b** (TIC 197793664) dims every 3.13 days, and we measured 69 dips between 2018 and 2025. Its radius is about 2.4 Earth radii.
- **Marion-G43 b** (TIC 46313382) dims every 3.44 days, and we measured 46 dips. Its radius is about 2.0 Earth radii. In one of the seven sectors half of the dips come about an hour late. That may be noise.

Both passed the raw images and a second check that had four false signals and two known planets hidden in its list. The check passed both planets and none of the false signals. For Marion-G42 b none of 300 shuffles of its star's light gives a signal as strong. For Marion-G43 b five do, and its search score of 7.5 lies below our limit of 7.8. We keep it, because the raw images show it at 8.8σ, but we grade it thin. By the rule that we use for TIC 53787276 below, it would not be on the list, so doubt it.

The other batch gave no candidate. Of its 17 unlisted signals, 15 vanished or moved to a neighbor star in the raw images. TIC 319470880 dims by a depth that changes, which is no sign of a planet. The last one is worth a second look: **TIC 53787276** may have a planet of about 2.7 Earth radii with a year of 13.95 days, which would get as much light as Earth. The signal lies on the right star, but noise alone gives as strong a signal in 0.2% of shuffles of this star, and with 4,000 stars that happens several times. In the raw images it reaches only 5.6σ. We do not count it.

## 7. What could still be wrong

- **Noise.** We expect that a few of the candidates are noise, most likely among those with thin evidence, with three or four dips, or with periods below a day.
- **A higher limit (note added with Data Release 3).** The third paper of this survey (Peyton 2026c) measured 78 signals that must be noise, because the search had found them in light turned upside down. In our own measurement of the raw pixels, 13 of the 63 from red dwarfs reached 5σ, the limit of this paper. None of the 15 from orange and sun-like stars did. We now ask for 6.2σ everywhere. Two candidates of this paper lie between the two limits, Marion-97 b and Marion-G61 b. Both circle orange dwarfs and are graded thin. They passed the second check, so they stay on the lists, but doubt them first.
- **Hidden stars.** We took no sharp images, but ExoFOP has them for six of our stars, from the WIYN telescope (Marion-78, 81, 84 and 88), Gemini South (Marion-95) and Keck (Marion-111). It names one companion, the faint star beside Marion-81. For Marion-92 b and 106 b another star further out could be the source (Section 5). A faint companion within an arcsecond would make the planet larger than we say, and a pair of eclipsing stars could imitate one. The odds in Table 3 allow for both.
- **Shared light.** All checks used the same recorded light, so they are not fully independent. A second telescope would be.
- **Period errors.** K2 saw most of these stars only once, years ago. For a candidate with a period of 15 days the predicted time of a transit in 2027 is uncertain by several hours to a day, so the next transit needs a long watch or a search in other light. The exceptions are the stars that K2 watched twice.
- **Earlier claims.** Many private searches are posted online every week, and we cannot read them all. Two large lists are not public (Section 4). Volunteers were first with nine of our candidates, two more are open (Section 4), and there may be more.

**What would settle it.** Most of the dips are too shallow for TESS. For the candidates with TESS light we would expect 4σ at best, and we see nothing that decides. Most of the candidates need a large telescope on the ground, a space telescope such as CHEOPS, or a measurement of the star’s wobble. The best targets for that are K2-116 and the bright stars of Marion-90 b, Marion-91 b, Marion-88 b and Marion-78 b, with magnitudes between 10.3 and 11.5. The deepest dips are those of the two TESS candidates, Marion-G42 b (0.50%) and Marion-G43 b (0.36%). Among the K2 candidates they reach 0.15%, for Marion-G51 b. Telescopes of about 1 meter on the ground may catch these.

## 8. Conclusions

- We found 64 planet candidates around 58 stars of the K2 mission. Volunteers had seen nine of them before us, two are open, and the other 53 are new as far as we know. Of the 64, 37 measure 1.6 Earth radii or less.
- K2-116 may have four planets smaller than Venus, all closer to it than 0.06 times the distance from Earth to the Sun. It is close and bright enough for a space telescope to test.
- For planets of 1.2 to 1.6 Earth radii, the search finds more than eight out of ten at periods below five days, and about half between ten and twenty.
- 31 more signals that stand on none of the usual lists had been reported before in two theses, by the volunteers of Planet Hunters and Exoplanet Explorers, in a paper, or in a private search. Lists of K2 planets should take them in.
- The first two papers together list 192 candidates around 173 stars. None is confirmed.

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Marion Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Another instance of the same model carried out the second checks. It may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for the K2 and TESS data, the ESA Gaia archive, and 2MASS. The lists of earlier finds are those of the first paper and those named in Section 4. A data package, Marion Survey Data Release 2, goes with this paper. It holds the tables, the light curves of every candidate star, every single dip that we measured, the results of the checks, the fake planets and the code. It is public, with the packages of the other papers, at [github.com/ogienet/marion-survey](https://github.com/ogienet/marion-survey).

**Acknowledgments.** This work uses data from the Kepler, K2 and TESS missions, which were funded by NASA’s Science Mission Directorate and obtained from the MAST archive at the Space Telescope Science Institute; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; and from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and the National Science Foundation. It made use of the NASA/IPAC Infrared Science Archive, the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, all operated by Caltech under contract with NASA. We thank the volunteers of Planet Hunters and Exoplanet Explorers, whose public lists of K2 finds go deeper than most papers. Software: astropy, batman, matplotlib, numba, numpy, pandas, REBOUND, scipy and TRICERATOPS.

## Changes in version 5

- **Marion-111 b.** Volunteers had seen it before us, at half its year. Version 4 told of their signal but still counted the planet candidate as new. Now the credit is theirs (Section 4).
- **Marion-78 b and 81 b are open.** We no longer count them as new, because others had pointed telescopes at their stars before us. The third and fourth papers of this survey give a signal no number for the same reason, and now one rule holds for all. So 53 of the 64 candidates are new as far as we know, not 56.
- **Marion-98 b.** Its star is on the long list of Kostov et al. (2025). A new note says so and tells what we found in the TESS light.
- **Earlier reports.** Volunteers had noted at least five signals of Table 5 before us, and one dip of a sixth. They also had two signals of Table 4 before the thesis that we had named. Vidar87 was first with the known candidate at 10.55 days around Marion-101.

No candidate was added or removed, and no measured number changed.

## Changes in version 4

- **Credit.** Volunteers had seen five more of our candidates before us: Marion-83 b, 89 b, 89 c, G50 b and G55 b. With the three of ProtoJeb21's list that makes eight. Section 4 names them, and we no longer count the eight as new. Seven signals of Table 4, the known one of Marion-G50 and that of Marion-G58 have earlier finders than the ones that we had named, and “a volunteer” there is zoo3hans.
- **Second stars.** New notes on Marion-92, 99 and 106. Something massive, most likely a second star, pulls on Marion-99.
- **Sharp images.** The notes on Marion-78 and 81 say that somebody may have seen the dips before us.
- **Marion-111 b.** A signal at half its year was known to volunteers, and a shallow dip half way between ours may be there.
- **Grazing.** The word was too strong for three of the five candidates.
- **A signal with a number.** The signal of 4.141 days in Table 5 is Marion-83 c now.

No candidate was added or removed.

## Changes in version 3

- **Grazing transits.** The earlier versions called five radii lower limits. They are middle values, and Table 3 now gives their errors and says how shallow the dips really are.
- **Sizes.** A paragraph in Section 5 says that the planets come out 7% smaller in the EVEREST light.
- **Credit.** ProtoJeb21 probably saw Marion-84 b, 84 c and 112 b first. zoo3hans posted the signal of EPIC 248527709 before Hidalgo Soto (2020). A new paragraph names the finders of the known planets and candidates of all nine shared stars.
- **Checks.** The six signals that are weak in K2SC are named, and so are the weak sides of Marion-111 b and G43 b.
- **Data.** The data package is public.

No candidate was added or removed.

## Changes in version 2

- **Credit.** Version 1 named Hidalgo Soto (2020) as the first to report the signal of EPIC 249675967 at 9.95 days. Iskra Georgieva had reported it in a master's thesis two years earlier ([Georgieva 2018](#references)). Table 4 now says so.
- **More lists read.** The check against Skydex and Zenodo is new, and so is the note on the list of del Alcázar et al. (2021), both in Section 4.
- **Data Release 2.** One of the test signals in its table `second_check.csv` was labeled as a false signal. It is the known planet K2-334 b, which we had entered with a wrong transit time. The counts in this paper were right. The table has one more doubtful row than Section 4 counts, because Marion-G55 b stands in it a second time, with twice its year.

No candidate and no number in the tables of candidates changed.

## Appendix: signals that we do not count

**Table 4. Signals that others reported first.** Our search found them too. They stand on none of the usual lists. Radii are ours, from the depth of the dip in the search. “Planet Hunters” are the public lists of the volunteers named, and links to their names lead to the forum of Exoplanet Explorers.

| Star | Period (days) | Radius (Earth = 1) | First reported by |
| --- | --- | --- | --- |
| EPIC 201390048 (K2-162) | 12.720 | 0.9 | [Santoni 2026](https://doi.org/10.5281/zenodo.25399045) |
| EPIC 201445392 (K2-8) | 1.939 | 1.1 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 206049452 | 6.949 | 1.1 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 211506851 | 3.387 | 1.3 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 211506851 | 6.860 | 1.5 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 211611158 (K2-185) | 14.777 | 1.1 | [ProtoJeb21, February 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/548251?comment=912367), and [de Leon et al. 2021](https://arxiv.org/abs/2108.05621) |
| EPIC 212006318 (K2-375) | 2.543 | 1.5 | zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l84) |
| EPIC 212006318 (K2-375) | 30.662 | 2.4 | zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l84) |
| EPIC 212229602 | 6.461 | 2.0 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 212409658 | 4.128 | 2.4 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 212691422 (K2-196) | 22.307 | 2.5 | [ProtoJeb21, February 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/548251?comment=912367), and zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000008/discussions/DPH0001l7t) |
| EPIC 214254518 | 10.644 | 1.4 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 220650843 | 2.953 | 1.3 | [ProtoJeb21, September 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=716241), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297), with twice the period |
| EPIC 228759584 | 14.802 | 1.6 | zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001id0) |
| EPIC 230607978 | 0.701 | 1.3 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 231301799 | 3.189 | 1.6 | Dolorous_Edd, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001idt), and Hidalgo Soto 2020. Our search found three, four and six times this period |
| EPIC 245928102 | 5.165 | 1.7 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 245955351 | 7.984 | 3.0 | zoo3hans, October 2018, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000008/discussions/DPH0001l8o/#5bc78f59338e15005d0004c1), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 246061904 | 0.714 | 1.3 | zoo3hans, September 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ie0) |
| EPIC 246061904 | 3.395 | 2.1 | zoo3hans, September 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ie0), and Hidalgo Soto 2020 |
| EPIC 246891819 (K2-395) | 16.435 | 2.3 | Dolorous_Edd, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l3k), and Hidalgo Soto 2020 |
| EPIC 247384685 | 1.623 | 1.2 | [Vidar87, April 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/16686947), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 248527709 | 0.903 | 1.7 | zoo3hans, December 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l5s), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 248828117 | 2.897 | 1.6 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 249363326 | 21.058 | 1.7 | Dolorous_Edd and zoo3hans, November 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l6i/#5a1f0170b9419063d50040ed), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297), all with half the period |
| EPIC 249373875 | 18.146 | 3.0 | zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l6i) |
| EPIC 249675967 | 9.950 | 2.6 | Dolorous_Edd, November 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l6i/#5a1f0170b9419063d50040ed), [Georgieva 2018](http://www.diva-portal.org/smash/get/diva2:1250657/FULLTEXT01.pdf), and Hidalgo Soto 2020 |
| EPIC 249707254 | 12.344 | 1.5 | Dolorous_Edd and zoo3hans, November 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l6i/#5a1f0170b9419063d50040ed), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 249881494 | 7.226 | 1.2 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 250143219 | 3.471 | 1.3 | zoo3hans, November 2017, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l6i/#5a1f22ecb941906e40004272), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297) |
| EPIC 251399501 | 5.617 | 1.6 | zoo3hans, [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l71) |

**Table 5. Signals set aside.** They passed the search, but not one of the later tests. EPIC 212881943 and EPIC 248604454 scored below 7 in the search. The second checker had noticed them. Some may still be planets. Volunteers had noted at least five of them before us, and one dip of a sixth, as the table says.

| Star | Period (days) | Radius (Earth = 1) | Why |
| --- | --- | --- | --- |
| EPIC 205483055 | 4.256 | 1.5 | Doubtful in the second check |
| EPIC 205967062 | 2.148 | 0.8 | Too weak in the raw pixels |
| EPIC 211158189 | 9.865 | 1.7 | Doubtful in the second check |
| EPIC 211671694 | 0.408 | 0.8 | Too weak in the raw pixels |
| EPIC 211879192 | 0.435 | 0.6 | Too weak in the raw pixels |
| EPIC 211958456 | 35.007 | 2.2 | Too weak in the raw pixels |
| EPIC 212007527 | 0.755 | 1.0 | Too weak in the raw pixels |
| EPIC 212065078 | 1.629 | 0.6 | A shallower dip half a period away; the true period may be 0.81 days |
| EPIC 212152087 | 0.613 | 7.0 | A second dip half a period away: a pair of stars. The volunteer [Kress](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7788198) had noted that on April 8, 2017. |
| EPIC 212343667 | 13.833 | 2.9 | The light is lost on a brighter star 3.9″ away. [Vidar87](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=645503) had posted it on July 5, 2017. |
| EPIC 212810680 | 0.740 | 0.8 | Too weak in the raw pixels |
| EPIC 212881943 | 6.854 | 1.1 | Too weak in our own pixels |
| EPIC 213932923 | 0.409 | 0.8 | Too weak in the raw pixels |
| EPIC 220479940 | 0.662 | 0.9 | Too weak in the raw pixels. [sjoh1141](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7653639) had marked it as a transit on December 15, 2017. |
| EPIC 227588204 | 15.845 | 1.8 | Turned down by the second check. [Dolorous_Edd](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001idt/#595b54ae61ec36008c0000d7) had noted two dips of this star on July 4, 2017, and one of them belongs to this signal. |
| EPIC 228766372 | 8.643 | 1.3 | Too weak in the raw pixels |
| EPIC 228886750 | 11.551 | 1.9 | Too weak in the raw pixels |
| EPIC 229005363 | 1.543 | 2.7 | Probably a pair of stars (a brightness wave has the same period, and Gaia sees an unresolved double) |
| EPIC 231180423 | 0.496 | 0.7 | Too weak in the raw pixels |
| EPIC 232175483 | 9.065 | 1.8 | Too weak in the raw pixels. [Dolorous_Edd](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001idt/#595b54ae61ec36008c0000d7) had posted it on July 4, 2017, with 9.044 days. |
| EPIC 236235077 | 0.651 | 1.0 | Too weak in the raw pixels. [Vidar87](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=764452) had posted it on October 19, 2017, with half this period. |
| EPIC 246087929 | 0.629 | 0.9 | Too weak in the raw pixels |
| EPIC 246131569 | 0.425 |  | The light is lost off the star |
| EPIC 246401789 | 0.482 | 1.1 | Too weak in the raw pixels |
| EPIC 247047370 | 33.644 | 1.6 | Eight times the year of a known planet of 4.21 days |
| EPIC 247314223 | 0.573 | 1.1 | The dimming lasts 5 of 13.7 hours, too long for a planet |
| EPIC 247422570 | 16.384 | 2.9 | Too weak in the raw pixels |
| EPIC 248526107 | 0.488 | 1.1 | Too weak in the raw pixels |
| EPIC 248604454 | 4.141 | 1.1 | Noticed by the second check, but weak in the EVEREST light (3.6σ). Now Marion-83 c, in the fourth paper of this survey |
| EPIC 249697701 | 1.197 | 0.6 | A shallower dip half a period away, and the dip lasts too long |
| EPIC 249811063 | 2.132 | 1.0 | Too weak in the raw pixels |

## References

- Aigrain, S., Parviainen, H., & Pope, B. J. S. 2016, K2SC. [arXiv:1603.09167](https://arxiv.org/abs/1603.09167)
- Arney, G. N. 2019, signs of life on planets of K dwarfs. [arXiv:2001.10458](https://arxiv.org/abs/2001.10458)
- Campante, T. L., et al. 2015, five planets smaller than Earth around Kepler-444. [arXiv:1501.06227](https://arxiv.org/abs/1501.06227)
- Cao, E. B. 2026, a catalog of 32,651 TESS signals (files closed to readers). [doi:10.5281/zenodo.24233587](https://doi.org/10.5281/zenodo.24233587)
- Cuntz, M., & Guinan, E. F. 2016, the case for dwarf K stars. [arXiv:1606.09580](https://arxiv.org/abs/1606.09580)
- Dattilo, A., et al. 2019, planets in K2 found with deep learning. [doi:10.3847/1538-3881/ab0e12](https://doi.org/10.3847/1538-3881/ab0e12)
- de Leon, J. P., et al. 2021, planets in overlapping K2 campaigns. [arXiv:2108.05621](https://arxiv.org/abs/2108.05621)
- del Alcázar, M., del Ser, D., & Fors, O. 2021, TFAW K2 survey: an insight into a few hundreds of new Earth-sized planetary candidates. [doi:10.5281/zenodo.4728131](https://doi.org/10.5281/zenodo.4728131)
- Dressing, C. D., et al. 2017, planets of low-mass stars in K2 campaigns 1 to 7. [arXiv:1703.07416](https://arxiv.org/abs/1703.07416)
- Exoplanet Explorers volunteers 2017 and 2018, remarks on signals of K2. [zooniverse.org](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk)
- Foreman-Mackey, D., et al. 2015, planet candidates from K2 campaign 1. [arXiv:1502.04715](https://arxiv.org/abs/1502.04715)
- Gaia Collaboration 2016, the Gaia mission. [arXiv:1609.04153](https://arxiv.org/abs/1609.04153)
- Georgieva, I. 2018, Searching for Exoplanets in K2 Data, master's thesis, Luleå University of Technology. [diva-portal.org](http://www.diva-portal.org/smash/get/diva2:1250657/FULLTEXT01.pdf)
- Giacalone, S., et al. 2021, TRICERATOPS. [arXiv:2002.00691](https://arxiv.org/abs/2002.00691)
- Hidalgo Soto, D. 2020, detection and characterization of exoplanets with space telescopes, PhD thesis (in Spanish), Universidad de La Laguna. [riull.ull.es](https://riull.ull.es/xmlui/handle/915/24297)
- Howell, S. B., et al. 2014, the K2 mission. [arXiv:1402.5163](https://arxiv.org/abs/1402.5163)
- Kostov, V. B., et al. 2025, eclipsing pairs of stars in TESS light, and a list of stars with dips. [arXiv:2506.05631](https://arxiv.org/abs/2506.05631). The list of 872,720 stars is its table 2, [VizieR J/ApJS/279/50](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/279/50)
- Kruse, E., et al. 2019, new planet candidates in K2 campaigns 0 to 8. [arXiv:1907.10806](https://arxiv.org/abs/1907.10806)
- Lafarga, M., et al. 2026, RAVEN planet candidates. [arXiv:2603.22597](https://arxiv.org/abs/2603.22597)
- Lissauer, J. J., et al. 2012, stars with several Kepler candidates. [arXiv:1201.5424](https://arxiv.org/abs/1201.5424)
- Luger, R., et al. 2018, EVEREST. [arXiv:1702.05488](https://arxiv.org/abs/1702.05488)
- Montet, B. T., et al. 2015, validation of planets in K2 campaign 1. [arXiv:1503.07866](https://arxiv.org/abs/1503.07866)
- Pecaut, M. J., & Mamajek, E. E. 2013, colors and temperatures of dwarf stars. [arXiv:1307.2657](https://arxiv.org/abs/1307.2657)
- Peyton, J. 2026a, The Marion Survey: rocky planet candidates around red dwarfs, with Data Release 1 (first paper). [alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates)
- Peyton, J. 2026c, The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2, with Data Release 3 (third paper). [alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2)
- Peyton, J. 2026d, The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once, with Data Release 4 (fourth paper). [alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited)
- Planet Hunters volunteers 2015 to 2018, K2 finds of campaigns 0 to 19. [talk.planethunters.org](https://talk.planethunters.org/boards/BPH0000007)
- ProtoJeb21 2021, list of K2 planet candidates, April 2021. [forum.kerbalspaceprogram.com](https://forum.kerbalspaceprogram.com/topic/201407-wip-kopernicus-1122-citizen-science-planet-pack/)
- Rein, H., & Liu, S.-F. 2012, REBOUND. [arXiv:1110.4876](https://arxiv.org/abs/1110.4876)
- Ricker, G. R., et al. 2015, TESS. [arXiv:1406.0151](https://arxiv.org/abs/1406.0151)
- Santoni 2026, a second planet candidate around K2-162. [doi:10.5281/zenodo.25399045](https://doi.org/10.5281/zenodo.25399045)
- Skrutskie, M. F., et al. 2006, 2MASS. [doi:10.1086/498708](https://doi.org/10.1086/498708)
- Vanderburg, A., & Johnson, J. A. 2014, K2SFF. [arXiv:1408.3853](https://arxiv.org/abs/1408.3853)
- Vanderburg, A., et al. 2016, planet candidates from the first year of K2. [arXiv:1511.07820](https://arxiv.org/abs/1511.07820)
- Zink, J. K., et al. 2019, new K2 candidates from citizen scientists. [arXiv:1903.00474](https://arxiv.org/abs/1903.00474)
- Zink, J. K., et al. 2021, Scaling K2 IV, planets of campaigns 1 to 8 and 10 to 18. [arXiv:2109.02675](https://arxiv.org/abs/2109.02675)
