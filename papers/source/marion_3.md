# The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2

Version 5, December 26, 2026 · Jason Peyton (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144))

Marion Survey, Long Beach, California · ogiebo@gmail.com

This version corrects the first four, posted on December 24 and 25. The candidates are the same. The volunteer Dolorous_Edd had the right year of K2-251 b and the dips of a bright double star long before us, and this version says so. Lists near the end say what changed.

## Abstract

We report 27 planet candidates around 27 stars, 25 of them new as far as we know. They come from the light that the Kepler space telescope recorded during its K2 mission. This third paper of the Marion Survey goes where the first two did not. It tests 62 faint signals of red dwarfs that the first paper had set aside, and it looks for planets whose years are so long that K2 saw them cross their star only twice. We also measured 78 signals that must be noise, because the search had found them in light turned upside down. Thirteen of them pass the limit that the first two papers had set for our own measurement of the raw pixels, so we raise that limit here. Of the candidates, 15 have radii of 1.6 Earth radii or less and may be solid rock. Two larger ones get about as much light as Earth. Marion-G68 b has 2.2 Earth radii, a year of 59.7 days and 78% of Earth’s light, but K2 recorded only two of its transits. Marion-G73 b has 2.4 Earth radii, a year of 21.5 days and as much light as Earth. Both circle red dwarfs and are probably wrapped in gas. A separate instance of the AI model that ran the search checked every candidate without knowing which entries of its lists were false. It turned down all 18 false ones. It also noticed that the listed year of a known planet, K2-251 b, is half of the true one, which the volunteer Dolorous_Edd had given in 2017. None of the candidates is confirmed.

## 1. Introduction

The Marion Survey looks for small planets in public data. Its first paper searched the light of more than 102,000 red dwarfs, the smallest stars, and its second that of about 31,900 orange and sun-like stars ([Peyton 2026a, 2026b](#references)). Both left two gaps in the data of K2, the second life of the Kepler telescope. From 2014 to 2018, K2 watched one field after another along the ecliptic in 20 campaigns, most of them about 80 days long ([Howell et al. 2014](https://arxiv.org/abs/1402.5163)).

- **Faint signals.** In the first paper we followed up only the stronger signals of the smaller red dwarfs. That left 62 signals with search scores between 7.1 and 8.8.
- **Long years.** Our search asks for at least three dips, so it misses planets with longer years. Others have the same gap. Kruse et al. ([2019](https://arxiv.org/abs/1907.10806)) write that their search is less sensitive to planets with one or two transits. Yet this is where the mild planets are. A planet that gets as much light from a red dwarf as Earth gets from the Sun has a year of about 15 to 60 days.

This paper closes both gaps as far as the data allow. Names go on from the second paper. Marion-117 to Marion-132 are stars with a candidate of up to 1.85 Earth radii. Marion-G63 to Marion-G73 hold only larger ones, which probably carry a thick layer of gas.

## 2. Faint signals, and what noise looks like

**The signals.** The 62 faint signals belong to 61 of the 19,701 smaller red dwarfs, those up to 0.46 Sun radii, that the first paper searched. All show in two published versions of the light, EVEREST ([Luger et al. 2018](https://arxiv.org/abs/1702.05488)) and K2SFF ([Vanderburg & Johnson 2014](https://arxiv.org/abs/1408.3853)).

**The question.** The next step in our work is to measure the light again from the raw pixels of the telescope with our own program. The first two papers asked for 5σ there. Is that enough? The two published versions and our own start from the same photons, so noise in the photons shows in all three.

**The test.** We turned to signals that must be noise. We had searched the light curves of the first two papers upside down, where every dip is in truth a brightening, and 78 such signals had passed the search. We now measured each of them in the raw pixels, exactly as we measure a real signal. Table 1 and Figure 1 show the result.

**Table 1. Noise in our own measurement of the raw pixels.**

| Stars | Noise signals measured | 5σ or more | 6.2σ or more | Strongest |
| --- | --- | --- | --- | --- |
| Smaller red dwarfs, up to 0.46 Sun radii | 47 | 10 | 1 | 7.1σ |
| Larger red dwarfs | 16 | 3 | 1 | 7.2σ |
| Orange and sun-like stars | 15 | 0 | 0 | 4.5σ |

![Strength of noise and of signals in our own pixels](../../figures/paper_3_figure_1_noise.png){width=6.6in}

**Figure 1.** Strength of the dips in our own measurement of the raw pixels. Each point is one signal. Red triangles are signals from light turned upside down, blue circles the faint signals of this paper, and gray circles the K2 candidates of the first two papers. The solid line is the limit of this paper.

Among red dwarfs, 13 of 63 noise signals pass 5σ. The old limit is too low for them. We now ask for 6.2σ, which one noise signal in 47 from the smaller red dwarfs still passes. We chose this value after we had measured the signals, to lie just above the second strongest of the 47, which reaches 6.0σ. So the limit was not set blind, and noise may pass it a little more often than that.

With the old limit of 5σ, three more signals that the second check passed would be on our lists: EPIC 212365619 at 12.60 days, EPIC 247832255 at 21.47 days and EPIC 247192465 at 1.90 days. Table 6 has them. Three pairs of single dips that no known planet or candidate explains lie between the two limits as well (Section 3). We dropped them without a second check.

**The faint signals fall into two groups.** Of the 62, 35 lie below 5σ and scatter around 2.5σ, as noise does. Twenty-five lie above 6.2σ, most of them between 6.5σ and 9σ. Only two lie in between. Of the 25 strong ones, one belongs to another star, one is a listed pair of eclipsing stars, one had been reported before, and one looked doubtful in the second check. The other 21 are on our lists. Two of them, Marion-128 b and G69 b, had been reported before as well (Section 4). (Section 4 names a second signal that belongs to another star. It is among the 35 weak ones.)

**What this means for the first two papers.** Our own pixels give a value for 133 of the 136 K2 candidates on their lists, and 13 of them have less than 6.2σ: Marion-46 b, 49 b, 59 b, 67 b, 68 c, 69 c, 73 b, 76 b and 97 b on the main list, and Marion-G29 c, G33 b, G41 b and G61 b on the list of larger ones. All 13 carry the grade “thin”. We leave them on the lists, because each also passed the second check, which the noise signals of this test did not go through. But they are the ones to doubt first. This is not quite even-handed, since the three signals named above passed the second check too and are not on our lists. The 13 stay because their names are in use. The first paper guessed that 10 to 20 of its 126 candidates are noise, and the new numbers fit that guess.

## 3. Planets that cross their star twice

**Search.** We looked for single dips in the light of 80,110 stars from the first two papers: 47,630 red dwarfs, 15,592 orange dwarfs and 16,888 sun-like stars. The dips had to be as long as those of a planet with a year of some weeks. Two dips of a star make a pair if their depths agree and if they are 12 to 80 days apart. For the candidates and the fake planets, both dips had to reach 5.2σ in EVEREST and 3.2σ in K2SFF, on stars with up to nine such dips. For the count under “Noise” we asked for 5σ and 3.5σ and left out stars with more than four such dips. There were 337 of them in the real light and none in the light turned upside down.

**Fake planets.** We put 19,787 fake planets with years of 18 to 75 days into the light and searched again. Table 2 shows how many came back among those that crossed their star at least twice while K2 watched.

**Table 2. Share of fake planets with long years that the search finds.** Columns give the planet radius (Earth = 1).

| Stars | 1.0–1.4 | 1.4–1.8 | 1.8–2.4 | 2.4–3.1 | 3.1–4.0 |
| --- | --- | --- | --- | --- | --- |
| Red dwarfs | 4% | 11% | 27% | 47% | 63% |
| Red dwarfs brighter than magnitude 14.5 | 18% | 50% | 61% | 74% | 77% |
| Orange dwarfs | 8% | 30% | 59% | 78% | 85% |
| Sun-like stars | 8% | 34% | 64% | 81% | 86% |

**Noise.** The real light gives 1,014 pairs on 433 stars, and the light turned upside down gives 26 pairs on 24 stars. If both dips must reach 6σ, the numbers are 676 and two. At 7σ they are 492 and zero. So noise makes few pairs. Most of the real ones belong to eclipsing stars and to planets that are already known.

**From pairs to candidates.** We took out dips that fit a listed period of their star, pairs too deep or too large for a planet, and stars whose light brightens about as strongly as it dims. We also took out pairs for which no year is possible, because K2 watched other dates on which the dip had to come back and it did not. That left 73 pairs on 67 stars. We measured them in the raw pixels, and 38 pairs on 36 stars reached 5σ. Then we looked at these 36 stars one by one.

- On 20 stars at least one of the two dips belongs to a planet or candidate that others or we had found before.
- On three more the pair is weaker than 6.2σ in our own pixels.
- One is a restless star with another dip half way between the two.
- One is a bright double star that we describe in Section 5.

That left eleven stars. We added one whose dips are clear in both published versions of the light but weak in ours. The second check (Section 4) let the pairs of eight of these twelve stars stand. Two of the eight turned out to have been reported by others, so six new ones remain.

**Is the year right?** Two dips could also come from a planet whose year is a half, a third or a smaller part of the time between them. For all six stars we looked at the dates in between, down to one sixth. K2 watched at least one such date for every star and every fraction, and there a dip of full depth is missing at 7σ or more. So if one planet makes both dips, its year is the one that we give. For one of the six, Marion-G67 b, we found a third dip later, and it fits (Section 5). For the other five we cannot rule out that the dips come from two different planets of the same star, each seen once.

## 4. Checks

All signals went through the tests of the first two papers.

- **The right star.** We checked where in the image the light is lost. Two of the faint signals belong to other stars, those of EPIC 219322196 and EPIC 220361443. The second one comes from the companion of the star, EPIC 220361409, which is 2.3″ away. That star has the same signal on our list, but it is too weak in our own pixels.
- **Earlier reports.** We looked up every star in our lists, on the ExoFOP site, in the theses of [Georgieva (2018)](#references) and [Hidalgo Soto (2020)](#references), in the forum of Planet Hunters, in the full text of papers on K2 planets, in the list of single transits by [LaCourse & Jacobs (2018)](#references), and on the web. Four signals on three stars had been reported before. They are in the appendix, with credit, and we do not count them. Two of our candidates had been seen before as well, which we learned only after version 3 of this paper. The volunteer Vidar87 posted both in the forum of Exoplanet Explorers in 2017, Marion-128 b on [August 19](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=703509) with 11.307 days and Marion-G69 b on [September 12](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=727103) with 7.99 days. They keep their numbers, because the numbers are in use, but we do not count them as new.
- **Skydex and Zenodo.** On December 24 we compared all 219 candidates of our three papers with the 2,395 entries of [Skydex](https://skydex.org), an open index of discoveries in astronomy, and with the titles and abstracts of about 21,000 works on Zenodo. None of them claims one of our signals. Dai & Dai ([2026](https://doi.org/10.5281/zenodo.25390960)) have the signals of Marion-27 b and Marion-G9 b, two of our TESS candidates, among those that they set aside.
- **Lists that we could not check.** del Alcázar et al. ([2021](https://doi.org/10.5281/zenodo.4728131)) found 220 new candidates in K2 data, most of them around faint low-mass stars and six in habitable zones. Their text names only one, EPIC 248828117. As far as we know, the full list is not public, so some of our K2 candidates may be on it. Cao ([2026](https://doi.org/10.5281/zenodo.24233587)) has a catalog of 32,651 TESS signals, but its files are closed to readers.
- **Second check.** A separate instance of the same AI model wrote and ran its own programs on the raw pixels. Its lists held 39 of our signals, 18 false signals and seven known planets, and it did not know which were which. It turned down all 18 false signals and passed six of the known planets. The last one is the subject of Section 7. Of our own signals it passed 34, called three doubtful and turned down two. We dropped those five. On a later list of four bright stars the checker also saw that we had entered a known planet, K2-222 b, with four times its true year.
- **Shared clocks.** Light from a bright pair of eclipsing stars can spill over many other stars. [Dattilo et al. (2019)](https://doi.org/10.3847/1538-3881/ab0e12) list 28,029 signals of K2 stars, from campaigns 1 to 8, 10 and 12 to 16. We compared their clocks with those of 150 of the 163 K2 candidates of our three papers. No other star has the same period, or half or twice of it, at the same times. Three have three times the period, which is as many as random start times give. K2 saw the other 13 candidates only in campaigns 0, 11, 17 and 18, which the list leaves out. For these we folded the light of all other stars that we had searched in the same campaign, 1,252 to 5,405 of them, on the clock of the candidate, and counted the stars that show a repeating dip there. Together the 13 clocks have 30 such stars, and random start times give 54 on average. At half, twice and three times the period there are 162, against 164.
- **A third version of the light.** K2SC ([Aigrain et al. 2016](https://arxiv.org/abs/1603.09167)) played no part in the search. It covers 15 of our 27 candidates. Thirteen of them show in it at 5σ or more. In a blind search of this light, nine are the strongest signal of their star. The two exceptions are Marion-131 b, with 3.6σ, and Marion-G66 b, for which K2SC holds only one of the two dips, in noisy light.
- **The odds of a false planet.** TRICERATOPS ([Giacalone et al. 2021](https://arxiv.org/abs/2002.00691)) weighs a planet of the star against pairs of eclipsing stars and against planets of a hidden companion. The typical odds are 8%. They run from 1% (Marion-G66 b) to 26% (Marion-124 b). Added up, we expect fewer than one pair of eclipsing stars among the 27 candidates, and two or three planets that circle another star than we think. The odds do not include noise.

**Evidence grades.** They follow the first two papers. A candidate gets one point for each of these: 8.3σ or more in the EVEREST light, 7σ or more in our own pixels, dips in two campaigns or 10σ in both of these measurements, a pass in the second check, and 7σ or more in that check. Five points make the evidence strong, four fair, and three or fewer thin. We lowered the grade of Marion-G64 b by hand, because its two dips differ in depth by 4.8σ in our own light. For stars with two dips the grade says how sure the dips are, not the year.

## 5. The candidates

Tables 3 and 4 list all 27 candidates. Fifteen have radii of 1.6 Earth radii or less, one has 1.82, and eleven are larger. The evidence is strong for one, fair for 15 and thin for eleven. Four circle their star in less than a day. The smallest, Marion-127 b, measures 1.03 Earth radii.

**Table 3. Positions and timing.** Magnitudes are in the Kepler band. Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Positions are for epoch 2017.5, those of Marion-G63 to Marion-G67 for epoch 2016. The last column counts the transits with usable light in the raw pixels.

| Name | Star | RA (°) | Dec (°) | Mag | Period (days) | Mid-transit (BJD − 2,450,000) | Transits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-117 b | EPIC 212149044 | 133.3216 | 23.0116 | 15.8 | 3.350370(18) | 7201.2196(36) | 36 |
| Marion-118 b | EPIC 212365619 | 203.3702 | −15.7341 | 16.5 | 2.04484(20) | 7257.4069(23) | 38 |
| Marion-119 b | EPIC 210396566 | 62.9205 | 13.3863 | 15.5 | 1.60067(10) | 7097.0410(16) | 42 |
| Marion-120 b | EPIC 211906884 | 123.9684 | 18.8289 | 16.3 | 2.672258(21) | 7203.263(4) | 45 |
| Marion-121 b | EPIC 211977843 | 129.0796 | 19.8985 | 16.4 | 0.9668440(35) | 7202.8320(27) | 128 |
| Marion-122 b | EPIC 202067585 | 103.4648 | 16.5337 | 15.0 | 6.8573(26) | 6786.2439(29) | 5 |
| Marion-123 b | EPIC 247991373 | 69.7906 | 25.7414 | 14.2 | 29.5058(36) | 7868.3915(28) | 3 |
| Marion-124 b | EPIC 216372661 | 281.9352 | −22.4660 | 14.3 | 0.739504(55) | 7342.4496(16) | 92 |
| Marion-125 b | EPIC 211740785 | 130.7408 | 16.4772 | 16.2 | 2.66204(13) | 8160.5979(53) | 49 |
| Marion-126 b | EPIC 249450518 | 228.5616 | −22.3764 | 16.3 | 0.477787(39) | 8033.6279(16) | 173 |
| Marion-127 b | EPIC 210956268 | 58.3140 | 22.2828 | 15.9 | 0.758206(57) | 7097.6073(15) | 92 |
| Marion-128 b | EPIC 201299484 | 178.4593 | −2.4586 | 15.5 | 11.3065(22) | 6848.620(4) | 6 |
| Marion-129 b | EPIC 249354366 | 233.2420 | −23.6586 | 16.0 | 2.07551(29) | 8032.1392(36) | 42 |
| Marion-130 b | EPIC 228729463 | 189.4904 | −9.8904 | 15.7 | 14.8400(43) | 7619.2881(51) | 5 |
| Marion-131 b | EPIC 212145282 | 128.0054 | 22.9322 | 14.9 | 5.146142(25) | 7201.583(4) | 24 |
| Marion-132 b | EPIC 248145258 | 70.4552 | 26.9777 | 14.9 | 5.06966(76) | 7861.6710(29) | 15 |
| Marion-G63 b | EPIC 212885541 | 203.7935 | −2.4086 | 13.6 | 34.061(6) | 8201.7110(43) | 2 |
| Marion-G64 b | EPIC 210708830 | 58.2263 | 18.4902 | 13.3 | 31.4976(64) | 7084.9053(38) | 2 |
| Marion-G65 b | EPIC 248789049 | 157.6841 | 10.4208 | 14.3 | 46.6839(96) | 7910.9645(83) | 2 |
| Marion-G66 b | EPIC 228739306 | 182.8173 | −9.4142 | 13.3 | 25.9604(73) | 7618.3042(55) | 2 |
| Marion-G67 b | EPIC 202137680 | 95.4460 | 18.0178 | 14.7 | 18.670(3) | 6784.832(8) | 3 |
| Marion-G68 b | EPIC 246264910 | 354.7753 | −3.7663 | 15.1 | 59.733(10) | 7742.0656(57) | 2 |
| Marion-G69 b | EPIC 210463761 | 58.9701 | 14.7781 | 15.8 | 7.99091(88) | 7097.9697(21) | 9 |
| Marion-G70 b | EPIC 246272151 | 350.0795 | −3.6257 | 16.5 | 7.3985(14) | 7776.6631(37) | 11 |
| Marion-G71 b | EPIC 211482594 | 129.2109 | 12.8872 | 16.3 | 7.230000(28) | 7201.4288(35) | 17 |
| Marion-G72 b | EPIC 212278969 | 207.4154 | −18.1864 | 16.8 | 2.58227(20) | 7257.2728(18) | 31 |
| Marion-G73 b | EPIC 212297550 | 203.1657 | −17.6056 | 15.8 | 21.4786(34) | 7265.7095(39) | 4 |

**Table 4. Stars and planets.** Star radii and masses are in units of the Sun, planet radii in units of Earth, and light in units of what Earth gets from the Sun. Depth is the square of the radius ratio, corrected for the light of neighboring stars. The dip itself is up to a fifth deeper, because the middle of a star is brighter than its edge. Where a planet crosses near the edge of its star, the dip is shallower: about 0.3% for Marion-G69 b and 0.4% for Marion-G71 b in the 30-minute exposures of K2. The errors of the planet radii include 4% for the star. Marion-G69 b and G71 b may only graze their stars. By the middle values of the fits, G71 b does. Their radii are middle values with wide errors, and the planets could be much larger.

| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (%) | Length (h) | Planet radius | Light | Evidence | Odds false |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-117 b | 174 | 0.40 | 0.40 | 3,540 | 0.117 | 1.3 | 1.51 +0.23 −0.15 | 22 | fair | 8% |
| Marion-118 b | 139 | 0.23 | 0.20 | 3,270 | 0.329 | 0.9 | 1.46 +0.11 −0.11 | 16 | fair | 8% |
| Marion-119 b | 62.7 | 0.20 | 0.17 | 3,030 | 0.337 | 0.7 | 1.25 +0.30 −0.17 | 14 | fair | 17% |
| Marion-120 b | 134 | 0.36 | 0.34 | 3,340 | 0.098 | 1.3 | 1.22 +0.11 −0.11 | 21 | fair | 5% |
| Marion-121 b | 187 | 0.41 | 0.41 | 3,450 | 0.083 | 1.0 | 1.30 +0.11 −0.10 | 109 | fair | 11% |
| Marion-122 b | 76.7 | 0.22 | 0.19 | 3,350 | 0.295 | 1.3 | 1.33 +0.13 −0.12 | 3.4 | fair | 8% |
| Marion-123 b | 125 | 0.45 | 0.44 | 3,830 | 0.090 | 2.7 | 1.46 +0.10 −0.11 | 1.92 | fair | 7% |
| Marion-124 b | 76.9 | 0.30 | 0.28 | 3,400 | 0.156 | 0.8 | 1.29 +0.10 −0.09 | 100 | thin | 26% |
| Marion-125 b | 200 | 0.35 | 0.33 | 3,360 | 0.179 | 1.3 | 1.60 +0.13 −0.13 | 20 | thin | 5% |
| Marion-126 b | 204 | 0.38 | 0.37 | 3,430 | 0.144 | 0.7 | 1.59 +0.37 −0.18 | 247 | thin | 11% |
| Marion-127 b | 85.3 | 0.21 | 0.18 | 3,190 | 0.209 | 0.5 | 1.03 +0.56 −0.20 | 48 | thin | 24% |
| Marion-128 b | 149 | 0.42 | 0.42 | 3,620 | 0.156 | 1.9 | 1.82 +0.25 −0.23 | 5.1 | thin | 20% |
| Marion-129 b | 185 | 0.38 | 0.37 | 3,410 | 0.124 | 1.2 | 1.47 +0.13 −0.13 | 34 | thin | 6% |
| Marion-130 b | 111 | 0.28 | 0.25 | 3,400 | 0.221 | 1.9 | 1.43 +0.17 −0.14 | 1.68 | thin | 16% |
| Marion-131 b | 99.5 | 0.25 | 0.22 | 3,210 | 0.205 | 1.2 | 1.22 +0.18 −0.13 | 4.7 | thin | 15% |
| Marion-132 b | 124 | 0.42 | 0.41 | 3,670 | 0.103 | 1.5 | 1.47 +0.17 −0.16 | 16 | thin | 14% |
| Marion-G63 b | 220 | 0.68 | 0.69 | 4,330 | 0.118 | 4.2 | 2.53 +0.18 −0.17 | 4.4 | strong | 2% |
| Marion-G64 b | 265 | 0.77 | 0.80 | 4,960 | 0.110 | 3.3 | 2.78 +0.20 −0.20 | 9.8 | fair | 3% |
| Marion-G65 b | 383 | 0.72 | 0.73 | 4,620 | 0.106 | 5.0 | 2.54 +0.15 −0.15 | 4.0 | fair | 2% |
| Marion-G66 b | 401 | 0.88 | 0.92 | 5,420 | 0.085 | 4.9 | 2.80 +0.14 −0.15 | 22 | fair | 1% |
| Marion-G67 b | 192 | 0.56 | 0.56 | 4,060 | 0.135 | 3.4 | 2.26 +0.13 −0.13 | 6.1 | fair | 3% |
| Marion-G68 b | 175 | 0.46 | 0.45 | 3,840 | 0.203 | 3.6 | 2.24 +0.15 −0.16 | 0.78 | fair | 11% |
| Marion-G69 b | 177 | 0.42 | 0.42 | 3,440 | 0.384 | 1.1 | 2.87 +3.01 −0.68 | 6.6 | fair | 21% |
| Marion-G70 b | 276 | 0.36 | 0.35 | 3,510 | 0.302 | 1.6 | 2.18 +0.35 −0.28 | 6.6 | fair | 6% |
| Marion-G71 b | 219 | 0.39 | 0.38 | 3,420 | 0.710 | 1.0 | 3.60 +5.18 −1.12 | 6.7 | fair | 19% |
| Marion-G72 b | 119 | 0.21 | 0.18 | 3,160 | 0.753 | 1.0 | 2.02 +0.15 −0.14 | 9.4 | thin | 8% |
| Marion-G73 b | 123 | 0.29 | 0.26 | 3,360 | 0.579 | 1.8 | 2.38 +0.49 −0.35 | 1.01 | thin | 15% |

**Sizes.** The depths come from our own light curves of the raw pixels. In the published EVEREST light the dips of the 27 candidates are 15% shallower in the median, which would make the planets 8% smaller. Part of the gap may come from EVEREST, which can eat into faint dips and does not take off the light of neighbor stars. Part of it may be luck, because a signal also had to pass a limit in our own light. For the 22 candidates whose own star gives at least 95% of the light, the gap is 11%.

**Notes on single stars.**

- **Marion-119 b** circles the nearest star of the list, 205 light-years away. TESS has watched the star too, and at the predicted times its light shows a dip of the right depth, at 3.3σ. One random clock in six does as well, so this decides nothing. Dattilo et al. (2019) had this signal in the training set of their program, labeled as junk, which means neither a planet nor a pair of stars.
- The star of **Marion-121 b** very likely belongs to the Beehive cluster, about 610 light-years away ([Rebull et al. 2017](https://arxiv.org/abs/1703.07031); [Hunt & Reffert 2024](https://arxiv.org/abs/2403.05143)). So its age is probably 600 to 900 million years. The star turns once in 9.4 days.
- **Marion-123 b** has the longest year among the candidates with three or more transits, 29.5 days.
- **Marion-124 b** has the highest odds of being false, 26%. Only 45% of the light in our aperture comes from its star. We corrected the depth for that. Two stars as bright as its own lie 8.5″ and 8.9″ away. Each of them would only have to dim by about 0.2% to make the dips, and the raw pixels do not rule them out.
- **Marion-130 b** rests on five transits. In a blind search of the K2SC light it is the strongest signal of its star.
- **Marion-131 b** belongs to a pair of red dwarfs that are almost equally bright and 1.4″ apart. Our own images do not settle which of them it circles. The second check places the dips on the star named here (p = 0.003 for the other one). It passed the signal, but not by much.
- **Marion-132 b** is the weakest candidate that passed the second check, at 5.2σ. A faint star lies 2.7″ from its own.
- **Marion-G63 b** is the only candidate of this paper with strong evidence.
- **Marion-G64 b** has a star with another candidate, at 5.74 days ([del Ser et al. 2022](https://arxiv.org/abs/2210.10805)). In our light the first dip is 0.131% ± 0.008% deep and the second 0.077% ± 0.008%, on the scale of Table 4, and the thrusters fired during the second. The second check found the two alike.
- **Marion-G65 b** has two dips that differ in our own light, 0.079% and 0.128% deep on the scale of Table 4, with an error of 0.010% each. That is a difference of 3.6σ. In EVEREST they are 0.097% and 0.122% deep, a difference of only 1.7σ, so we leave the grade at fair.
- **Marion-G66 b** would be the second planet of K2-248, whose planet b has a year of 7.17 days ([zoo3hans, who credits Dolorous_Edd, October 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001id0/#580cba9fd55a0c3f9d0000ca); Livingston et al. 2018). The thrusters fired at the start of both dips.
- **Marion-G67 b** comes from campaign 0, the test run of the mission. We found it by its two dips of May 7 and May 26, 2014. K2 has no light from March 27 to April 20, so the two transits before May are lost. But it also watched the star on March 12, before the telescope pointed steadily, and there is a third dip. EVEREST shows it at 7σ, with a depth of 0.08% ± 0.01% against 0.09% to 0.12% in May, depending on the method. In our own measurement of the raw pixels it reaches 4σ, with 0.12% ± 0.03% against 0.14% and 0.15%. With all three dips the year is 18.670 days. The earlier versions had 18.653 days, from the two dips of May in our own light.
- **Marion-G69 b** and **G71 b** may only graze their stars.

![Folded transits of the candidates](../../figures/paper_3_figure_2_transits.png){width=6.6in}

**Figure 2.** Light of each star around the predicted transit, with all transits folded together. Each panel gives the name without “Marion-” and the period in days. Points are averages with their uncertainty. The red line is the fitted transit. Time is in units of the transit length and light in units of the fitted depth.

![Planet radius against light](../../figures/paper_3_figure_3_radius_and_light.png){width=6.6in}

**Figure 3.** Planet radius against the light that the planet gets, which falls to the right. Blue circles are the main list, brown squares the larger candidates. Filled marks have strong evidence, pale ones fair and white ones thin. Arrows mark planets that may only graze their stars and could be larger. Crosses are three signals that missed one of our limits (Section 6). Small gray dots are the candidates of the first two papers. One of them, Marion-G58 b, is too large for the frame. The green bands show the habitable zone of a star of 3,500 K after [Kopparapu et al. (2014)](https://arxiv.org/abs/1404.5292), dark for the narrow limits and pale for the wide ones. The dashed line marks 1.6 Earth radii.

![Single transits of nine candidates](../../figures/paper_3_figure_4_single_transits.png){width=6.6in}

**Figure 4.** Single transits of the six candidates that we found by two transits and of three others with mild temperatures. The third transit of Marion-G67 b, on March 12, 2014, is not shown. Black points are our own light, blue circles EVEREST. The red line is the transit that was fitted to all transits of the planet together. Each panel gives the date.

**A bright double star with two dips.** EPIC 236344753 (TIC 83168309) is a star of magnitude 10.3 in the Kepler band, about 310 light-years away. Gaia splits it into two orange dwarfs of similar brightness. They lie 1.89″ apart, about 180 times the distance from Earth to the Sun, and move together. K2 recorded two dips of 0.047%, each 4.6 hours long, on October 7 and November 10, 2016, 33.84 days apart (Figure 5). Half way between them the light is steady. The image of so bright a star overflows, so our own aperture loses most of each dip, as it did for K2-116 in the second paper. The second checker got the star on a separate list of four bright stars and added up whole columns of pixels instead. It measured the two dips together at 20σ, ruled out every shorter fraction of the time between them, and placed the lost light on the brighter star, at about 4σ against the fainter one. If one planet makes both dips, it has about 2.4 Earth radii and gets about ten times as much light as Earth. We give it no name of ours, because others were on its track long before us. The volunteer Dolorous_Edd posted it on [July 4, 2017](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001idt/#595b54ae61ec36008c0000d7), with a year of 33.825 days. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=83168309) shows a spectrum of July 2017 and sharp images of April 2018, but no result, and we found none published. TESS watched the star in one sector, in April 2025. Its light is too unsteady there for so small a dip, and gaps cover about half of the time in which the dip could have come.

![Two dips of the bright double star EPIC 236344753](../../figures/paper_3_figure_5_bright_double_star.png){width=6.6in}

**Figure 5.** The two dips of EPIC 236344753 and the light half way between them, in the two published versions of the light. The red line is the fitted transit.

## 6. Mild planets

**Marion-G68 b** (EPIC 246264910) circles a red dwarf 569 light-years away in 59.7 days. It gets 78% of the light that Earth gets and lies inside the narrow limits of the habitable zone. We saw two transits, on December 19, 2016 and February 17, 2017. They are alike in depth and length, and both show in three versions of the light. With 2.24 Earth radii the planet is more likely wrapped in gas than rocky. The star has a companion, a red dwarf 2.4 magnitudes fainter and 2.2″ away, which is about 390 times the distance from Earth to the Sun. Gaia shows that the two move together. In the images the light is lost on the brighter star.

**Marion-G73 b** (EPIC 212297550) belongs to a red dwarf 403 light-years away. Its year has 21.5 days, and it gets as much light as Earth. For such a small star that lies inside the wide limits of the habitable zone, but not the narrow ones. We measured four transits. Its radius of 2.4 Earth radii also points to a planet with much gas. The dips take away 0.6% of the light, which a telescope of one or two meters on the ground could see. The evidence is thin, because the star is faint and K2 watched it once.

**Marion-123 b** and **Marion-130 b** are small enough to be rocky and get 1.9 and 1.7 times as much light as Earth. Venus gets 1.9 times.

**Three signals that missed one of our limits.** We do not count them, but they would be the best finds of this paper if they were real, so we name them.

- **EPIC 212365619, 12.60 days.** The star of Marion-118 b seems to have a second planet of 1.7 Earth radii, which would get 1.4 times as much light as Earth. All seven of its dips are there. The second checker noticed this signal by itself and later passed it on a blind list, at 6.3σ. In our own pixels it reaches 6.0σ, just below our limit of 6.2σ. We knew this value when we set the limit (Section 2).
- **EPIC 202067585, 13.85 days.** The star of Marion-122 b, only 250 light-years away, shows three more dips at this spacing. They would come from a planet of 1.3 Earth radii with 1.3 times Earth’s light. The second check found them doubtful (4.9σ).
- **EPIC 247832255, 21.47 days.** Four dips fit a planet of 1.75 Earth radii with 1.8 times Earth’s light. The second check passed it at 7.5σ, but it reaches only 5.8σ in our own pixels.

## 7. The year of K2-251 b is 18.6 days

K2-251 (EPIC 228758778) is a red dwarf about 480 light-years away. Livingston et al. ([2018](https://arxiv.org/abs/1806.11504)) validated its planet with a year of 9.301 days. The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/K2-251) lists this value. We had put the planet on a list for the second check with that year, and the checker turned it down, because every other dip is missing.

Figure 6 shows the light at the dates of the listed year. At four dates, each 18.60 days after the last, the star dims by 0.19%. On the two dates in between that K2 recorded, the light does not dim (−0.005% ± 0.019%). One more date falls into the gap of the campaign. Dattilo et al. (2019) list a signal of this star at 18.597 days, without a remark on the difference. The volunteer Dolorous_Edd had the right year before either paper came out, with 18.583 days [on February 1, 2017](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001id0/#589191897d25c70385000032).

So the year of K2-251 b is 18.597 days. Its radius stays as published, 2.35 Earth radii. But it circles 1.6 times farther out and gets 2.5 times less light than listed, about 3.4 times as much as Earth.

![Light of K2-251 at the dates of the listed year](../../figures/paper_3_figure_6_k2-251.png){width=6.6in}

**Figure 6.** K2-251 b at the dates of its listed year of 9.30 days, in two versions of the light. The first four panels are 18.60 days apart. The last two show the dates in between. The red line is a transit of the measured depth, dashed where the light does not follow it.

## 8. What could still be wrong

- **Noise.** One noise signal in 47 passes our new limit, so we expect about one of the 21 candidates of Section 2 to be noise. The limit was not set blind, so it could be a few more.
- **Two dips.** Five candidates rest on two transits. If their dips come from two different planets, the years are wrong. Marion-G67 b rests on three, one of them in light from before the telescope pointed steadily.
- **Hidden stars.** We took no sharp images. ExoFOP lists some of Marion-G66 from the WIYN telescope, and no companion. A faint companion within an arcsecond would make the planet larger than we say, and a pair of eclipsing stars could imitate one. The odds in Table 4 allow for both.
- **Shared light.** All checks used the same recorded photons, so they are not fully independent. A second telescope would be.
- **Dates.** K2 saw most of these stars only once, up to 12 years ago. The predicted time of a transit in 2027 is uncertain by 14 to 26 hours for the stars with two dips, and by 18 hours for Marion-G67 b. It is known to an hour or better for the five candidates whose stars K2 watched in both 2015 and 2018: Marion-117 b, 120 b, 121 b, 131 b and G71 b.
- **Earlier claims.** Many private searches are posted online every week, and we cannot read them all. Two large lists are not public (Section 4). A volunteer was first with two of our candidates, and there may be more.

**What would settle it.** Most dips are too shallow for TESS, and most stars too faint for a measurement of their wobble. The best targets for telescopes on the ground are the deepest dips: Marion-G72 b (0.9%) and Marion-G73 b (0.6%), then Marion-118 b, 119 b and G71 b (about 0.4% each).

## 9. Conclusions

- We found 27 planet candidates around 27 stars of the K2 mission. A volunteer had seen two of them before us, and the other 25 are new as far as we know. Of the 27, 15 measure 1.6 Earth radii or less.
- Two larger candidates, Marion-G68 b and Marion-G73 b, get about as much light as Earth.
- A pair of dips is a good sign of a planet with a long year. In the light of 80,110 stars, noise makes only two pairs in which both dips reach 6σ.
- Noise can look real in two published versions of the light and in a third measurement of the same pixels. Searches of K2 data should test this with light turned upside down.
- The year of K2-251 b is 18.597 days, twice the listed one. The volunteer Dolorous_Edd had given 18.583 days in February 2017, the earliest report that we know of.
- With the first two papers, the survey lists 219 candidates around 200 stars. The fourth paper (Peyton 2026d) adds eight. None is confirmed.

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Marion Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Another instance of the same model carried out the second checks. It may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for the K2 data, the ESA Gaia archive, and 2MASS. The lists of earlier finds are those of the first two papers and those named in Section 4. A data package, Marion Survey Data Release 3, goes with this paper. It holds the tables, the light curves of every candidate star, every single dip that we measured, the results of the checks, the noise test, the fake planets and the code. It is public, with the packages of the other papers, at [github.com/ogienet/marion-survey](https://github.com/ogienet/marion-survey).

**Acknowledgments.** This work uses data from the Kepler, K2 and TESS missions, which were funded by NASA’s Science Mission Directorate and obtained from the MAST archive at the Space Telescope Science Institute; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; and from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and the National Science Foundation. It made use of the NASA/IPAC Infrared Science Archive, the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, all operated by Caltech under contract with NASA. We thank the volunteers of Planet Hunters and Exoplanet Explorers, whose public lists of K2 finds go deeper than most papers. Software: astropy, batman, matplotlib, numba, numpy, pandas, scipy and TRICERATOPS.

## Changes in version 5

- **K2-251 b.** The volunteer Dolorous_Edd gave its right year in February 2017, before the papers that we had named. Section 7 says so now.
- **The bright double star.** Dolorous_Edd posted its two dips in July 2017 (Section 5).
- **Other credits.** The volunteer ajamyajax had called EPIC 234541521 of Table 6 a possible pair of stars in 2017. Version 4 said that zoo3hans credits Ivan with the known planet of Marion-G66. That is Dolorous_Edd.

No candidate was added or removed, and no measured number changed.

## Changes in version 4

- **Title.** It now says “planet candidates”, because nobody has confirmed any of them.
- **Credit.** Vidar87 had seen Marion-128 b and Marion-G69 b in 2017. Section 4 has the details, and we no longer count the two as new. zoo3hans, who credits Ivan, had posted the known planet of Marion-G66 before the paper that we named.
- **Marion-124 b.** A new sentence on two neighbors that could be the source of the dips.
- **Small points.** The word “graze” was too strong for Marion-G69 b, and the year that zoo3hans gave for EPIC 245989879 is 33.55 days.

No candidate was added or removed.

## Changes in version 3

- **Grazing transits.** The earlier versions called the radii of Marion-G69 b and G71 b lower limits. They are middle values, and Table 4 now gives their errors.
- **Sizes.** A paragraph in Section 5 says that the planets come out 8% smaller in the EVEREST light.
- **Marion-G67 b.** A third dip, on March 12, 2014, makes its year 18.670 days instead of 18.653.
- **Single stars.** The star of Marion-121 b very likely belongs to the Beehive cluster. The two dips of Marion-G65 b differ by 3.6σ in our own light, which the earlier versions left out. The finders of K2-248 b are named.
- **Rules.** Section 2 says where our limit was applied unevenly.
- **Data.** The data package is public.

No candidate was added or removed.

## Changes in version 2

An automatic review of our work pointed to five statements that did not fit the data. We checked them, and it was right each time. Four concern this paper. The fifth is a label in the data package of the second paper. No candidate and no number in the tables changed.

- **Depth.** Version 1 did not say that the depth in Table 4 is the square of the radius ratio, and it called the 0.71% of Marion-G71 b a dip. The light drops by only about 0.4%.
- **Shared clocks.** Version 1 said that we had compared all 163 K2 candidates with the list of Dattilo et al. (2019). That list covers 150 of them. The test for the other 13 is new.
- **The limit of 6.2σ.** Version 1 said that we had set it before we measured the second signal of EPIC 212365619. We set it afterwards.
- **The right star.** Version 1 counted one faint signal that belongs to another star. There are two, as Table 6 shows.

Also new are the check against Skydex and Zenodo, the note on two lists that are not public, and two lists that we had not read for version 1, those of Georgieva (2018) and of LaCourse & Jacobs (2018). Neither of the two holds a signal of this paper.

## Appendix: signals that we do not count

**Table 5. Signals that others reported first.** Our search found them too. Radii are ours.

| Star | Period (days) | Radius | Reported by |
| --- | --- | --- | --- |
| EPIC 220179502 | 6.594 | 1.2 | A. Paliwal on [GitHub](https://github.com/advaitpaliwal/EPIC220179502), October 2026 |
| EPIC 232198949 | 15.028 | 3.5 | [Hidalgo Soto 2020](#references) |
| EPIC 232198949 | 26.455 | 3.3 | [Hidalgo Soto 2020](#references) |
| EPIC 245989879 | 49.694 | 2.4 | The star was noticed by the volunteer zoo3hans in the [Planet Hunters forum](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ie0) in 2017, with 33.55 days. That spacing uses one more dip, which EVEREST does not show |

**Table 6. Signals set aside.** They passed the search, but not one of the later tests. Some may still be planets.

| Star | Period (days) | Radius | Why |
| --- | --- | --- | --- |
| EPIC 201097965 | 25.37 | 2.2 | Doubtful in the second check, and only 3.7σ in our own pixels |
| EPIC 201629650 | 38.13 | – | K2-13. The star shows many dips as strong as these two. Turned down by the second check |
| EPIC 202067585 | 13.85 | 1.3 | Doubtful in the second check. See Section 6 |
| EPIC 212365619 | 12.60 | 1.7 | 6.0σ in our own pixels, just below the limit. See Section 6 |
| EPIC 219322196 | 6.00 | – | The light is lost off the star |
| EPIC 220361443 | 0.90 | – | The light is lost on a companion 2.3″ away |
| EPIC 220535987 | 57.44 | – | Two jumps in the light, one of them after a cosmic-ray hit |
| EPIC 228961884 | 4.87 | – | Two dips of 7% from a listed pair of eclipsing stars |
| EPIC 229037753 | 25.30 | 2.9 | Doubtful in the second check |
| EPIC 234541521 | 41.36 | – | Two stars that eclipse each other, as [Wurmser](https://doi.org/10.5281/zenodo.25239103) also noted. The volunteer [ajamyajax](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001idt/#5967a85661ec360baf00000b) had called it a possible pair on July 13, 2017. A dip of 10.5% lies between the two |
| EPIC 247192465 | 1.90 | 0.9 | 5.2σ in our own pixels, below the limit |
| EPIC 247832255 | 21.47 | 1.8 | 5.8σ in our own pixels, below the limit. See Section 6 |

## References

- Aigrain, S., Parviainen, H., & Pope, B. J. S. 2016, K2SC. [arXiv:1603.09167](https://arxiv.org/abs/1603.09167)
- Cao, E. B. 2026, A Comprehensive Catalog of 32,651 Transiting Planet Candidates from TESS (files closed to readers). [doi:10.5281/zenodo.24233587](https://doi.org/10.5281/zenodo.24233587)
- Dai, V., & Dai, J. 2026, Astronomy - Exoplanets Campaign (a search of TESS light curves). [doi:10.5281/zenodo.25390960](https://doi.org/10.5281/zenodo.25390960)
- Dattilo, A., et al. 2019, planets in K2 found with deep learning. [doi:10.3847/1538-3881/ab0e12](https://doi.org/10.3847/1538-3881/ab0e12)
- del Alcázar, M., del Ser, D., & Fors, O. 2021, TFAW K2 survey: an insight into a few hundreds of new Earth-sized planetary candidates. [doi:10.5281/zenodo.4728131](https://doi.org/10.5281/zenodo.4728131)
- del Ser, D., et al. 2022, TFAW survey II: planets and candidates from K2. [arXiv:2210.10805](https://arxiv.org/abs/2210.10805)
- Gaia Collaboration 2016, the Gaia mission. [arXiv:1609.04153](https://arxiv.org/abs/1609.04153)
- Exoplanet Explorers volunteers 2017 and 2018, remarks on signals of K2. [zooniverse.org](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk)
- Georgieva, I. 2018, Searching for Exoplanets in K2 Data, master's thesis, Luleå University of Technology. [diva-portal.org](http://www.diva-portal.org/smash/get/diva2:1250657/FULLTEXT01.pdf)
- Giacalone, S., et al. 2021, TRICERATOPS. [arXiv:2002.00691](https://arxiv.org/abs/2002.00691)
- Hidalgo Soto, D. 2020, detection and characterization of exoplanets with space telescopes, PhD thesis (in Spanish), Universidad de La Laguna. [riull.ull.es](https://riull.ull.es/xmlui/handle/915/24297)
- Howell, S. B., et al. 2014, the K2 mission. [arXiv:1402.5163](https://arxiv.org/abs/1402.5163)
- Hunt, E. L., & Reffert, S. 2024, masses and sizes of star clusters. [arXiv:2403.05143](https://arxiv.org/abs/2403.05143)
- Kopparapu, R. K., et al. 2014, habitable zones and the mass of the planet. [arXiv:1404.5292](https://arxiv.org/abs/1404.5292)
- Kruse, E., et al. 2019, new planet candidates in K2 campaigns 0 to 8. [arXiv:1907.10806](https://arxiv.org/abs/1907.10806)
- LaCourse, D. M., & Jacobs, T. L. 2018, single transits in K2. [arXiv:1802.05823](https://arxiv.org/abs/1802.05823)
- Livingston, J. H., et al. 2018, 44 validated planets from K2 campaign 10. [arXiv:1806.11504](https://arxiv.org/abs/1806.11504)
- Luger, R., et al. 2018, EVEREST. [arXiv:1702.05488](https://arxiv.org/abs/1702.05488)
- Paliwal, A. 2026, K2 planet candidate EPIC 220179502. [github.com/advaitpaliwal/EPIC220179502](https://github.com/advaitpaliwal/EPIC220179502)
- Peyton, J. 2026a, The Marion Survey: rocky planet candidates around red dwarfs, with Data Release 1 (first paper). [alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates)
- Peyton, J. 2026b, The Marion Survey II: planet candidates around orange and sun-like stars watched by K2, with Data Release 2 (second paper). [alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2)
- Peyton, J. 2026d, The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once, with Data Release 4 (fourth paper). [alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited)
- Planet Hunters volunteers 2015 to 2018, K2 finds of campaigns 0 to 19. [talk.planethunters.org](https://talk.planethunters.org/boards/BPH0000007)
- Rebull, L. M., et al. 2017, spins of stars in Praesepe, the Beehive cluster. [arXiv:1703.07031](https://arxiv.org/abs/1703.07031)
- Skrutskie, M. F., et al. 2006, 2MASS. [doi:10.1086/498708](https://doi.org/10.1086/498708)
- Vanderburg, A., & Johnson, J. A. 2014, K2SFF. [arXiv:1408.3853](https://arxiv.org/abs/1408.3853)
- Wurmser 2026, eclipsing binaries among bright southern stars. [doi:10.5281/zenodo.25239103](https://doi.org/10.5281/zenodo.25239103)
