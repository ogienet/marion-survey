# The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once

Version 4, December 26, 2026 · Jason Peyton (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144))

Marion Survey, Long Beach, California · ogiebo@gmail.com

This version corrects the first three, posted on December 24 and 25. The candidates and their numbers are the same. Volunteers had noted three of them before us, and Section 5 names those who were first. Lists near the end say what changed.

## Abstract

We report eight planet candidates around eight stars, five of them new as far as we know. They come from the light that the Kepler space telescope recorded during its K2 mission. K2 came back to some of its fields after two and a half to three years. This fourth paper of the Marion Survey joins all visits to a star and searches 7,784 small and sun-like stars for planets whose years are too long to show three transits in one visit. Six of the eight are candidates of this kind, with years of 42.6 to 75.7 days or more. The best one is Marion-4 c, a possible planet of 1.4 Earth radii around a red dwarf 259 light-years away. It has a year of 75.7 days and gets 23 to 29% as much light as Earth, so it lies in the outer part of the habitable zone. The year rests on three transits, and the telescope moved during the last one. The star already had a candidate in our first paper. Marion-G74 b and Marion-G75 b get no more than about as much light as Earth. Both measure about 2.3 Earth radii and are probably wrapped in gas. Light turned upside down gives no pair of dips above our limit, but it gives a few false clocks, so we measured every signal again in the raw pixels. A separate instance of the AI model that ran the search then judged the signals in lists with false entries mixed in. It turned down all 27 false ones, most of them easy cases that only one version of the light shows. It passed the five known planets and three known candidates in the lists. Others had seen signs of three more candidates that we found, and probably of a fourth. We knew that before we gave out numbers, so we do not count those. For one of them, with 2.6 Earth radii, we add a first estimate of its year, perhaps 196 days. None of the candidates is confirmed.

## 1. Introduction

The Marion Survey looks for small planets in public data. Its first three papers list 219 candidates around 200 stars ([Peyton 2026a, 2026b, 2026c](#references)). Most come from K2, the second life of the Kepler telescope ([Howell et al. 2014](https://arxiv.org/abs/1402.5163)). K2 watched one field after another for up to 80 days each. A planet with a longer year crosses its star at most once in that time, and one crossing says little about the year.

But K2 returned to some fields. Campaigns 5, 16 and 18 share a field in Cancer, and campaigns 6 and 17 one in Virgo. The first visit and the later ones lie two and a half to three years apart. Taken together, they can show a planet with a year of two months several times, and they often fix its year to within a minute.

Others have used these overlaps. Dholakia et al. ([2020](https://arxiv.org/abs/1912.04287)) followed up 24 stars with a single dip in campaign 5 and found more dips for six of them. De Leon et al. ([2021](https://arxiv.org/abs/2108.05621)) studied 68 stars with candidates from campaigns 5 and 6 and validated 37 planets, one with a year of 52.7 days. Ten amateur astronomers looked through all of campaign 18 ([Castro-González et al. 2021](https://arxiv.org/abs/2109.03346)). Santoni ([2026](https://doi.org/10.5281/zenodo.25024946)) searched campaigns 5, 16 and 18 together and reported two new candidates.

Our first two papers joined the visits as well, but only looked for years of up to 42 days, and the third looked for two dips within one visit. Here we go further, for all stars of the first two papers that K2 watched at least twice. We look in two ways: for dips that repeat on a clock, with years of up to 450 days (Section 2), and for two like dips years apart (Section 3). We also look for further planets of the stars that are already on our lists (Section 4).

Names go on from the third paper. A new candidate at a star that has a number takes the next letter. Marion-133 is a new star with a candidate of no more than 1.85 Earth radii. For Marion-G74 to Marion-G77 we found only larger ones, which probably carry a thick layer of gas.

## 2. Dips that repeat over years

**The stars.** K2 watched 7,784 of our stars in two or more campaigns: 3,827 red dwarfs, 1,542 orange dwarfs and 2,415 sun-like stars. Of these, 4,947 lie in the Cancer field, 2,549 in the Virgo field and 288 in smaller overlaps.

**The search.** It works like the one of our earlier papers, but for years of up to 450 days. The light curves are those of EVEREST ([Luger et al. 2018](https://arxiv.org/abs/1702.05488)), and K2SFF ([Vanderburg & Johnson 2014](https://arxiv.org/abs/1408.3853)) serves as a check. We kept signals with a year of more than 25 days, at least three dips, a score of 8 or more in EVEREST and 3.3 or more in K2SFF. The score is the strength of the dips in units of the star's own noise, which we write as σ below.

**The result.** That left 28 signals on 27 stars. Sixteen belong to planets, candidates or signals that others had reported, and one is Marion-4 b from our first paper. The other eleven were on none of our lists. We measured them in the raw pixels of the telescope with our own program. Four reached our limit there (Section 5): Marion-4 c, Marion-133 b, Marion-G75 b and Marion-G76 c. The other seven are in the appendix.

**Noise.** We searched the same light upside down, where every dip is in truth a brightening, and once more with its pieces in a shuffled order. Table 1 shows the result.

**Table 1. Repeating signals in real light and in light without planets.** The last column counts signals on stars that have no planet or candidate, known or ours.

| Light | Signals | Stars | On stars without a planet |
| --- | --- | --- | --- |
| Real | 28 | 27 | 7 |
| Upside down | 2 | 2 | 2 |
| Shuffled | 81 | 43 | 3 |

On stars without a planet, light with no new planets in it gives two or three signals, against seven in the real light. So the search alone proves little, and the measurement in the raw pixels has to decide. Only one of the seven passed it, Marion-G75 b. The shuffled light holds a second warning. It has 78 signals on stars with planets or other known dips, because the dips of a known planet, thrown out of order, can fall on a false clock. Marion-4 c, Marion-133 b and Marion-G76 c share their stars with other planets. For these we took out the dips of the other planets first, and so did the second checker.

**Fake planets.** We put 15,504 fake planets with years of 25 to 250 days into the light and searched again. Table 2 shows how many came back above our limits, among those that crossed their star at least three times while K2 watched. That is the harder condition: 74% of the planets with years of 25 to 40 days meet it, 39% at 40 to 60 days, 8% at 60 to 90 days and 1% at 90 to 150 days.

**Table 2. Share of fake planets with three or more dips that pass our limits.** Columns give the planet radius (Earth = 1).

| Stars | 0.8–1.2 | 1.2–1.6 | 1.6–2.2 | 2.2–3.0 | 3.0–4.0 |
| --- | --- | --- | --- | --- | --- |
| Red dwarfs | 11% | 32% | 46% | 69% | 74% |
| Orange dwarfs | 8% | 52% | 85% | 90% | 83% |
| Sun-like stars | 12% | 65% | 86% | 89% | 72% |

## 3. Two dips, years apart

A planet with a year of several months may cross its star just once in each of two visits. We looked for such pairs.

**Single dips.** We marked every dip of 2 to 13 hours that reached 5σ in EVEREST. In the real light, 2,010 of the 7,784 stars have two or more of them, and 189 in the light turned upside down.

**Pairs.** Two dips in different campaigns make a pair if their depths agree within a factor of 1.7 and their lengths within a factor of 2.2. Table 3 counts the stars with a pair that no strong clock of the star explains. We set the limit at 6.5σ for each dip in EVEREST and 3.5σ in K2SFF. There the upside-down light has none. That is no proof, because we chose the limit on these same stars: up to three false pairs would still fit.

**Table 3. Stars with a pair of like dips years apart.** The limit is the strength that both dips must reach in EVEREST.

| Limit | Real light | Upside down |
| --- | --- | --- |
| 5σ | 33 | 13 |
| 5.5σ | 31 | 5 |
| 6σ | 29 | 2 |
| 6.5σ | 27 | 0 |

**What the 27 stars are.** On 16 stars the pair belongs to a planet, a candidate or a pair of eclipsing stars that others had listed. Two more had been reported as pairs ([LaCourse & Jacobs 2018](https://arxiv.org/abs/1802.05823); Dholakia et al. 2020). On two stars the dips are uneven and far too deep for a small planet, and on one they are single spikes in one version of the light. That leaves six stars. One is only the neighbor of another and shows its dips. One failed the second check. Three hold candidates that others had seen signs of (Section 8). The last one is Marion-G74 b.

**Clocks from single dips.** We also tried every year that the single dips of a star allow and asked whether all the dips are there that K2 should have seen, at least three of them. This works for 102 stars and for none in the upside-down light. All but five of these stars had planets, candidates or eclipsing companions listed by others. Two of the five are on our own lists already. For one of them, the star of Marion-G47, the new clock is a false one, because its dips fit the listed year of 39.52 days better. The other three are Marion-G75 b, which Section 2 had found as well, EPIC 212157852 (Section 8) and Marion-G77 b.

**Which year?** Two dips allow many years: the time between them, or a half, a third and so on. We went through all of them. A year is out if K2 watched one of its other dates and saw no dip. We weighed the years that remain in the way of Dholakia et al. (2020). A shorter year is more likely, because the orbit of such a planet lines up with our view more often and K2 catches it more easily. The length of the dips has to fit a planet in front of a star of this density. And NASA's TESS satellite watched some of the predicted dates. Figure 1 shows the outcome for two stars. For the outer planet of EPIC 211711685, a year of 196.26 days holds 49% of the weight from the K2 light alone, and 97% with TESS. That gain rests on one weak dip on October 13, 2021. Two versions of the TESS light show it at 2 to 3σ, a third one does not. For Marion-G74 b the year stays open.

![Years that remain for the outer planet of EPIC 211711685 and for Marion-G74 b](../../figures/paper_4_figure_1_years_that_remain.png){width=6.6in}

**Figure 1.** Years that remain for two planets that K2 saw once in each of two campaigns. The height gives the weight of each year, filled with TESS and open without it. Green shading marks the habitable zone of the star after [Kopparapu et al. (2014)](https://arxiv.org/abs/1404.5292). The narrow limits (dark) come from climate models, the wide ones (pale) from signs that Venus and Mars once had liquid water.

**Fake pairs.** We put 23,352 fake planets with years of 60 to 1,000 days into the light. Of these, 4,103 crossed their star exactly once in each of two campaigns, and we found 43% of them. Table 4 gives the shares by size. The chance to be caught once in each of two campaigns falls from 57% at 60 to 90 days to 19% at 130 to 200 days and 1% beyond 500 days.

**Table 4. Share of fake planets with one dip in each of two campaigns that the search finds.** Columns give the planet radius (Earth = 1).

| Stars | 0.8–1.2 | 1.2–1.6 | 1.6–2.2 | 2.2–3.0 | 3.0–4.0 | 4.0–5.0 |
| --- | --- | --- | --- | --- | --- | --- |
| Red dwarfs | 3% | 10% | 25% | 54% | 60% | 78% |
| Orange dwarfs | 2% | 13% | 45% | 82% | 91% | 92% |
| Sun-like stars | 1% | 16% | 53% | 82% | 93% | 93% |

## 4. Further planets of stars on our lists

We searched the 150 K2 stars and the 49 TESS stars on our lists again, after taking out the dips of all known planets and candidates. Here the limit was the star itself: we compared its strongest signal with the strongest ones in its own light, shuffled 300 times for K2 and 150 times for TESS. For K2 we measured the eight most convincing signals in the raw pixels. Three of them passed the checks in the raw pixels: Marion-4 c, which Section 2 had found as well, Marion-83 c and Marion-G15 c. The other five are in the appendix.

The TESS stars gave nothing that we trust. Two have no light in our files. The six strongest signals of the others have periods of less than a day and are smooth waves, as bright as they are dim. The next two are no stronger than chance allows among 47 stars.

## 5. Checks

All signals went through the tests of the first three papers, and some new ones that dips years apart call for.

- **Raw pixels.** We measured each signal again with our own program. It has to reach 6.2σ there, the limit that the third paper explains.
- **The right star.** For seven of the eight candidates the light is lost on the star, as far as the pixels can tell. For Marion-4 c our own value lies 2.3 ± 0.7″ to the east of it. One in 70 fake dips strays that far by chance, the second check puts the loss 0.8 ± 0.4″ from the star, and Gaia sees no other star within 16″. The second check placed the loss of Marion-133 b 3.3 ± 1.2″ from its star, but found no other star there. With all other dips of the star taken into account, our own value is 0.7 ± 1.8″.
- **Is the year right?** For planets with three or more dips, we looked at all dates that a half to a sixth of the year would add. The dips are missing there at 6σ or more. Marion-G76 c could also have twice the year that we give.
- **Do other stars dim at the same time?** When the telescope moves, many stars dim together. For each of the 19 dips of the six candidates with long years we counted how many of the other stars of the campaign, 1,938 to 8,286 of them, have a dip of 4σ or more in EVEREST at that moment. Usually about 0.2% do. For 16 dips the count is normal, at most 0.5%. Three stand out: the third dip of Marion-4 c (2.2%), the fourth of Marion-133 b (2.2%) and the second of Marion-G77 b (1.3%). But false dips of this kind rarely show in EVEREST and K2SFF at once, as those of our candidates do. Only 0.06% to 0.16% of the stars are dim in both at these moments. For Marion-4 c this holds for the hour and a half before the telescope moved (Section 7).
- **Cosmic rays.** We looked for exposures in which a single pixel jumps by more than six times its usual scatter, within 1.6 dip lengths of each dip. The candidates have two. One lies in the middle of the second dip of Marion-4 c, the other just outside the first dip of Marion-G74 b. We left both out of the fits, as well as three more near dips of the planets in Section 8.
- **Earlier reports.** We looked up every star in our lists of planets and candidates, on ExoFOP, a site where astronomers log their follow-up work, in the thesis of [Hidalgo Soto (2020)](#references), in the forum of Planet Hunters, in a list that the volunteer ProtoJeb21 posted in 2021, in the full text of papers on K2 planets, on Skydex and Zenodo, and on the web. Section 8 has what we found. Other teams have also looked at two stars of our candidates. K2-102 has a known planet. For EPIC 211711685 (Marion-133), [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=46378204) shows a spectrum of December 2015 and sharp images of 2019. The other two signals of that star explain this well enough, so we had counted Marion-133 b as new. But after version 2 of this paper we found an older list in the forum of Planet Hunters. On [October 10, 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fb7066d55a0c7bbb000a2b) the volunteer Dolorous_Edd noted Marion-133 b there with 49.56 days. A day later zoo3hans gave 49.92 days and credited Dolorous_Edd. In April 2018 Dolorous_Edd [had 49.84 days](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l71/#5ac14e2708855a4d0f000008), the same year as ours. The list of 2016 also has a single dip of the star of Marion-4, the one of May 2015 that belongs to Marion-4 c, and Shellface called it a candidate with a single transit in [December 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#58585fae95ad3619b80009b3). After version 3 we also went through the signals of K2 that the project Exoplanet Explorers had shown its volunteers. One of them is Marion-G75 b, with [21.275 days](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7774279), half of our year. The volunteer antonucci_alessandro called it a “possible superearth transit” on June 26, 2017. It is the same signal: folded at 21.275 days, the EVEREST light of campaign 5 shows a dip of 12.3σ at the time of ours and at most 4.6σ at any other. The three candidates keep their numbers, because the numbers are in use, but we do not count them as new. The years of Marion-4 c and G75 b are ours. Two large lists are not public, so we could not check them: 220 K2 candidates of del Alcázar et al. ([2021](https://doi.org/10.5281/zenodo.4728131)) and 32,651 TESS signals of Cao ([2026](https://doi.org/10.5281/zenodo.24233587)). Some of our candidates may be on them.
- **Second check.** A separate instance of the same AI model wrote and ran its own programs on the raw pixels. Its two lists held 19 of our signals, 27 false ones, five known planets and three known candidates, and it did not know which were which. Of the false ones, 22 were dips that EVEREST shows and K2SFF does not. The other five were clocks and pairs of dates that we had made up. The checker turned down all 27 and passed all eight known signals. Most of the false ones were easy to turn down, because one version of the light does not show them, so this test says little about harder cases. Of ours it passed 14, called four doubtful and turned down one. We dropped those five. Two of the 14 miss our limit in the raw pixels, and four have no number, because others had seen signs of them (Section 8).
- **TESS.** It watched four of our stars when we expect a transit: those of Marion-133 b, G75 b, G76 c and G77 b. Its light is too noisy to show any of these transits or to rule one out.
- **A fourth version of the light.** K2SC ([Aigrain et al. 2016](https://arxiv.org/abs/1603.09167)) played no part in the search. Of our eight stars it covers six, and only on the first visit. The dips of Marion-G74 b (12.6σ), Marion-G76 c (7.3σ) and Marion-G75 b (4.6σ and 7.8σ) show there. Those of Marion-133 b (1.8σ and 4.2σ) and Marion-G15 c (2.8σ) are weak. For Marion-4 c it has no light at the date of the first dip.
- **The odds of a false planet.** TRICERATOPS ([Giacalone et al. 2021](https://arxiv.org/abs/2002.00691)) weighs a planet of the star against pairs of eclipsing stars and against planets of a hidden companion. The odds of something else run from 1% (Marion-G77 b) to 26% (Marion-83 c). Added up, we expect about one of the eight to be something else, most likely a planet of another star. The odds do not include noise.

**Evidence grades.** They follow the first three papers. A candidate gets one point for each of these: 8.3σ or more in the EVEREST light, 7σ or more in our own pixels, dips in two campaigns or 10σ in both of these measurements, a pass in the second check, and 7σ or more in that check. Five points make the evidence strong, four fair, and three or fewer thin. For planets with two dips the grade says how sure the dips are, not the year.

## 6. The candidates

Tables 5 and 6 list the eight candidates. Three have radii of 1.6 Earth radii or less. The evidence is strong for six and thin for two. Figure 2 shows the dips of each candidate laid on top of each other, and Figure 3 every single dip of the six with long years.

**Table 5. Positions and timing.** Magnitudes are in the Kepler band. Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Positions are for epoch 2016, those of Marion-4, Marion-G74 and Marion-G75 for epoch 2017.5.

| Name | Star | RA (°) | Dec (°) | Mag | Year (days) | Mid-transit (BJD − 2,450,000) | Transits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-4 c | EPIC 211904757 | 130.1467 | 18.7965 | 14.1 | 75.66579(32) | 8134.9644(26) | 3 |
| Marion-83 c | EPIC 248604454 | 160.6707 | 5.9854 | 13.4 | 4.14079(62) | 7945.5558(35) | 19 |
| Marion-133 b | EPIC 211711685 | 133.5143 | 16.0713 | 12.4 | 49.84325(47) | 8103.7698(48) | 5 |
| Marion-G15 c | EPIC 206344313 | 337.0779 | −7.5420 | 16.0 | 10.8860(17) | 7013.5235(38) | 7 |
| Marion-G74 b | EPIC 212621588 | 199.9947 | −10.1005 | 14.4 | 53.33850(22) or longer | 8204.3826(27) | 2 |
| Marion-G75 b | EPIC 211407372 | 126.1627 | 11.7536 | 14.4 | 42.58002(23) | 7198.2133(22) | 3 |
| Marion-G76 c | EPIC 211970147 | 130.0559 | 19.7788 | 12.9 | 68.68809(27) or twice that | 8141.5451(21) | 3 |
| Marion-G77 b | EPIC 211514919 | 130.1816 | 13.3488 | 12.5 | 50.3325(16) | 8121.0995(33) | 3 |

**Table 6. Sizes and light.** Radii and masses of stars are in units of the Sun, planet radii in units of Earth. The depth is the square of the ratio of the radii. The dip itself is up to a fifth deeper, because the middle of a star is brighter than its edge. Marion-G76 c only grazes its star, so its dip is shallower, 0.09%. Light is relative to what Earth gets.

| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (%) | Length (h) | Planet radius | Light | Evidence | Odds false |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-4 c | 79.4 | 0.34 | 0.32 | 3,550 | 0.143 | 3.5 | 1.41 +0.07 −0.07 | 0.29 | strong | 7% |
| Marion-83 c | 220 | 0.71 | 0.72 | 4,550 | 0.022 | 1.5 | 1.16 +0.18 −0.15 | 95 | thin | 26% |
| Marion-133 b | 291 | 0.92 | 0.94 | 5,490 | 0.020 | 6.2 | 1.41 +0.07 −0.07 | 10 | strong | 4% |
| Marion-G15 c | 332 | 0.60 | 0.59 | 4,030 | 0.143 | 2.5 | 2.49 +0.29 −0.27 | 13 | thin | 4% |
| Marion-G74 b | 71.3 | 0.38 | 0.37 | 3,550 | 0.304 | 3.5 | 2.27 +0.23 −0.12 | 0.52 or less | strong | 11% |
| Marion-G75 b | 107 | 0.46 | 0.46 | 3,710 | 0.220 | 2.7 | 2.35 +0.12 −0.11 | 1.06 | strong | 18% |
| Marion-G76 c | 185 | 0.71 | 0.72 | 4,540 | 0.296 | 2.1 | 4.20 +4.88 −0.92 | 2.2 | strong | 14% |
| Marion-G77 b | 397 | 1.09 | 1.05 | 5,910 | 0.067 | 6.1 | 3.07 +0.14 −0.14 | 18 | strong | 1% |

![Folded transits of the eight candidates](../../figures/paper_4_figure_2_transits.png){width=6.6in}

**Figure 2.** The eight candidates in our own light. All transits of a candidate are laid on top of each other. The red line is the fitted transit. Each panel gives the year at the top and the depth of the dip at the bottom.

![Every transit of the six candidates with long years](../../figures/paper_4_figure_3_single_transits.png){width=6.6in}

**Figure 3.** Every transit of the six candidates with long years. Black points are our own light, blue circles EVEREST. The red line is the transit that was fitted to all transits of the planet together, for Marion-G77 b without the second one. An asterisk marks the three dips at a time when more than 1% of the other stars dim as well. The last two panels show the outer planet of EPIC 211711685, which we do not count (Section 8).

The sizes of the stars rest on distances from Gaia ([Gaia Collaboration 2016](https://arxiv.org/abs/1609.04153)) and on infrared brightness from 2MASS ([Skrutskie et al. 2006](https://doi.org/10.1086/498708)), as in the first paper.

**Marion-133 b** (EPIC 211711685) circles a star with 92% of the radius of the Sun, 948 light-years away, in 49.84 days. It may be solid rock. Its five dips are shallow, only 0.02%. One of them, on February 4, 2018, falls on a moment when 2.2% of the other stars dim in EVEREST. The last one comes 88 minutes late if each dip is timed by itself (3.9σ). In so shallow a dip that may be noise, or another planet may pull on this one. The star seems to have two more planets. One has a year of 15.46 days, which we see in all three campaigns. Dolorous_Edd listed it in [October 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fb7066d55a0c7bbb000a2b), and Zink et al. ([2020](https://arxiv.org/abs/2001.11515)) published it. The other one is in Section 8. The star may be double: a study of LAMOST spectra ([Jing et al. 2025](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/277/15)) puts the chance of a second star in its light at 53% to 83%, depending on the spectrum. The sharp images of 2019 show none. If there is one, all candidates of this star are larger than we say.

**Marion-G74 b** (EPIC 212621588) circles a red dwarf 232 light-years away. K2 saw it cross on August 9, 2015 and on March 26, 2018, 960.09 days apart. The dips take away 0.33% of the light. In our own light the second dip is deeper than the first by 3.8σ, in EVEREST the two agree. The depth, length and radius in Table 6 are middle values over all years that remain. With the shortest year alone, our own light asks for a deeper and shorter dip, 0.34% and 2.7 hours, and 2.4 Earth radii. EVEREST asks for 0.25%, 3.0 hours and 2.1 Earth radii. Eighteen years are possible, from 53.3 days on, and no single one stands out. All of them mean mild or cold light, 52% of Earth's at most. The years inside the habitable zone hold 70% of the weight, and with the others the planet is colder. The dips are close to a V in shape, so their form alone does not rule out a small star that only grazes the edge of this one. The odds count that as unlikely.

**Marion-G75 b** (EPIC 211407372) circles a red dwarf 349 light-years away in 42.58 days and gets about as much light as Earth. That is at the warm edge of the habitable zone, inside the wide limits but not the narrow ones. We saw three transits. A volunteer had marked the signal before us, with half this year (Section 5). But K2 saw two dates half way between transits, June 3, 2015 and June 14, 2018, and EVEREST shows no dip there (0.00 ± 0.01% on average). In the same light, the three transits take away 0.14%, 0.18% and 0.14% on average over their 2.7 hours.

**Marion-G76 c** (EPIC 211970147) belongs to K2-102, a star of the Beehive cluster. Mann et al. ([2017](https://arxiv.org/abs/1609.00726)) validated its planet K2-102 b, with 1.3 Earth radii and a year of 9.9 days. They give the age of the cluster as 790 million years, and their sharp images show no second star. The new candidate has a year of 68.69 days, or twice that. K2 has no light on a date that tells the two apart, and TESS is too noisy there. A third of the longer year, 45.8 days, is ruled out: on the one extra date that K2 saw, on December 8, 2017, the dip is missing at 8σ. The candidate only grazes the edge of the star, so its radius is uncertain, between 3.3 and 9 Earth radii. With the longer year it would get 88% of Earth's light. Most of its odds of being something else, 11 of 14%, are for a pair of eclipsing stars.

**Marion-G77 b** (EPIC 211514919) circles a star like the Sun in 50.33 days. Its second dip, on February 21, 2018, falls on a jump of the telescope of 0.8 pixels, so we left it out of the fit. It comes 37 ± 9 minutes late, and without it years of 75.5 and 151.0 days would be possible too. The versions of the light disagree about the first dip: it is 0.064% deep in ours, 0.035% in EVEREST and 0.020% in K2SFF. In EVEREST that is only half as deep as the third dip, a difference of 5σ. Two brighter stars 20 to 30″ away disturb the light. So the radius is less certain than Table 6 says.

**Marion-83 c and Marion-G15 c** are further planets of stars from our second and first paper. Both rest on thin evidence. Marion-83 c is small, hot and possibly rocky. The second paper had set its signal aside because it is weak in the EVEREST light, and that still holds. It is back because it stands out from the noise of its own star and passed the second check. The checker of the second paper had found the signal as well. Marion-G15 c reaches only 2.7σ in K2SFF. Its star has a published candidate as well, with a year of 5.23 days ([Kruse et al. 2019](https://arxiv.org/abs/1907.10806)). The years of its three planets, 2.46, 5.23 and 10.89 days, each come out at a little more than twice the one before.

## 7. Marion-4 c, a small candidate with mild light

**The star.** Marion-4 (EPIC 211904757) is a red dwarf with 34% of the radius and 32% of the mass of the Sun, 259 light-years away. Our first paper listed Marion-4 b, with 1.3 Earth radii and a year of 26.67 days. It gets 1.2 times as much light as Earth and lies at the warm edge of the habitable zone.

**The new candidate.** Marion-4 c circles the star in 75.666 days at 0.24 times the distance from Earth to the Sun. It measures 1.41 ± 0.07 Earth radii, so it is probably solid rock. It gets 29% as much light as Earth. For comparison, Mars gets 43%. The narrow limits of the habitable zone end at 25% for such a small star, so the planet lies inside them, near the outer edge. If we work out the light of the star in another way, from its infrared brightness and the table of dwarf stars of [Pecaut & Mamajek (2013)](https://arxiv.org/abs/1307.2657), the planet gets 23%. That is between the narrow limit and the wide one, 22%. A planet that far out keeps liquid water only if its air holds much carbon dioxide. We do not know whether it has any air.

**How rare is that?** In its table with one set of values for each planet, the NASA Exoplanet Archive lists five transiting planets of up to 1.6 Earth radii that get half of Earth's light or less: TRAPPIST-1 f, g and h, Kepler-62 f and Kepler-186 f, which it marks as disputed. For a few more it depends on the study. Kepler-1229 b has 1.34 Earth radii and 30% of Earth's light by [Torres et al. (2017)](https://arxiv.org/abs/1711.01267), but 2.06 Earth radii and 52% by [Berger et al. (2018)](https://arxiv.org/abs/1805.00231). Kepler-441 b has 1.64 Earth radii and 21% by [Torres et al. (2015)](https://arxiv.org/abs/1501.01101), but 1.46 Earth radii and 26% by Berger et al. LHS 1140 b had 1.43 Earth radii and 46% at first ([Dittmann et al. 2017](https://arxiv.org/abs/1704.05556)), but 1.73 and 43% in a newer study ([Cadieux et al. 2024](https://arxiv.org/abs/2310.15490)). So Marion-4 c would be one of about ten at most, if it is confirmed. Figure 4 shows it among the others.

![Planet radius against the light that the planet gets](../../figures/paper_4_figure_4_radius_and_light.png){width=6.6in}

**Figure 4.** Planet radius against the light that the planet gets. Left: all 227 candidates of the survey, except one with more than five Earth radii. Right: those with mild light, together with transiting planets from the NASA Exoplanet Archive. Dark green marks the narrow limits of the habitable zone for a star of 3,500 K, pale green the wide ones. The line at Marion-4 c leads to its light by the second estimate. The dashed line lies at 1.6 Earth radii, about where rocky planets end. The arrow at Marion-G74 b points to the longer years that remain possible, the one in the left panel marks a grazing transit.

**The three dips.** The year rests on three transits, and we looked at each of them closely (Figure 5).

- **May 8, 2015.** A clean dip. The volunteer Dolorous_Edd had noted it in October 2016, and Shellface called it a candidate with a single transit in December 2016 (Section 5). The thrusters fired once during it, but moved the star by only 0.05 pixels.
- **January 16, 2018.** One exposure in the middle of the dip shows normal light, in our curve and in EVEREST. A cosmic ray explains it: a single pixel jumps by 18 times its usual scatter. We left this exposure out. If we keep it, the radius comes out at 1.34 instead of 1.41 Earth radii.
- **June 16, 2018.** The thrusters fired near the middle of the dip and moved the star by a quarter of a pixel. Such jumps can make false dips, and 87 of 3,881 other stars dim at that moment in EVEREST. The first half of the dip holds up. Before the jump the star is dim in three exposures in a row in our light and in K2SFF, and in two of the three in EVEREST. For that hour and a half we compared EVEREST and K2SFF for 5,109 stars. Only three are dim by 4σ or more in both, and Marion-4 is one of them. For the other two the versions disagree about the depth by a factor of more than ten. After the jump, the versions disagree about Marion-4 as well: our light stays low, EVEREST recovers early, and K2SFF shows no dip any more. So the second half of this dip is uncertain.

![The three dips of Marion-4 c with the pointing of the telescope](../../figures/paper_4_figure_5_marion-4_c.png){width=6.6in}

**Figure 5.** The three dips of Marion-4 c. Top: our own light (black), EVEREST (blue circles), K2SFF (orange triangles) and the fitted transit (red). The cross is the exposure that a cosmic ray spoiled. Middle: the sum of all pixels around the star, without any correction. Bottom: motion of the star on the detector. Dashed lines mark exposures in which the thrusters fired. The band is as long as the fitted transit.

The dates support the third dip. The first two dips are 983.66 days apart. After what K2 saw in campaigns 5 and 16, 15 years remain possible for them, and these put only five dates into campaign 18. The third dip came within four minutes of one of the five. On the other four the star shows no dip. A dip at a random moment comes within ten minutes of one in 0.14% of cases. At a half to a sixth of the year the dips are missing at 9σ or more.

If the third dip were false after all, the first two would still make a pair, but with a longer year. Eight years would remain, from 89 to 984 days, and the planet would get 23% of Earth's light or less.

**What to do next.** TESS has watched the star in one sector so far. No transit of Marion-4 c fell into it, and one of Marion-4 b is lost in scattered light. The next transits of Marion-4 c that can be seen come on February 27 at 18:05, May 14 at 10:13 and October 12 at 18:11, 2027 (UTC, uncertain by about 20 minutes). The one in between, in July, comes when the star stands too close to the Sun. The light drops by 0.17% for three and a half hours. That is hard to see from the ground for a star of magnitude 14, but a large telescope could do it.

## 8. Candidates that others saw first

We found four more candidates that passed our checks, but others had seen them or signs of them before. We knew that before we numbered our finds, so these four have no number.

**Table 7. Candidates that others had seen signs of first.** Radii and years are ours. The percentage is the weight of the year (Section 3).

| Star | Year (days) | Radius | Light | Who |
| --- | --- | --- | --- | --- |
| EPIC 211711685 | 196.26 (49%, with TESS 97%) or others | 2.6 | 1.6 | Dolorous_Edd in the Planet Hunters forum, the first dip in [October 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fb7066d55a0c7bbb000a2b) and both dips on [April 1, 2018](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l71/#5ac14e2708855a4d0f000008). [Kovács (2020)](https://arxiv.org/abs/2008.10075) noted one more dip of this star in campaign 5, without a date |
| EPIC 212157852 | 91.931 | 1.7 | 5.0 | [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=175193825) shows a spectrum of November 2018 and sharp images of November 2019, but no result |
| EPIC 212563850 | 85.1, 78.0, 93.7 or others | 1.8 | about 1 | JKD in the [Planet Hunters forum](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ff3) in March 2016 (“maybe a 2 planet system”), and zoo3hans there in June 2016, with the dip of September 26, 2015. [Hidalgo Soto (2020)](#references) lists a second planet without a year. ProtoJeb21 had the star on a list in April 2021 |
| EPIC 211351097 | 53.02 (16%, with TESS 75%) or others | 3.0 | 17 | Martti_Holst_Kristiansen in the [Planet Hunters forum](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH00019on/#5638a9331cd22800b40002bc), November 2015, the first dip. LaCourse & Jacobs (2018), the first dip. JKD in the [same forum](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l84/#5bd4102b338e152123000248), October 2018, the second dip. Dholakia et al. (2020), both dips |

**EPIC 211711685** is the star of Marion-133 b. Its outer candidate made two dips of nine hours, on May 3, 2015 and January 8, 2018. They are among the clearest of this paper, and the first one is by far the strongest single dip of the star in campaign 5. So we take it for the event that Kovács (2020) mentions. The volunteer Dolorous_Edd had listed it in October 2016, and both dips in April 2018. Only the year is ours. The second dip is about a sixth deeper than the first in all three versions of the light, so two different planets are not ruled out. With a year of 196.26 days the planet gets 1.6 times as much light as Earth, a little less than Venus. That is just inside the wide limits of the habitable zone. With 2.6 Earth radii it is probably wrapped in gas.

**EPIC 212157852** is a bright star for this survey, with magnitude 11.0 in the Kepler band. It is about 500 light-years away and a little smaller than the Sun. Three dips of only 0.03% give a planet of 1.7 Earth radii with a year of 91.93 days. We could not find it in any paper or list. But astronomers do not take a spectrum and sharp images of a star like this without a reason, and no other planet of the star is known. So we assume that somebody had seen a dip. Much the same holds for the stars of Marion-22 b, 78 b and 81 b in our first two papers. Those have numbers already, but we no longer count them as new (Section 10).

**EPIC 212563850** is an orange dwarf 389 light-years away with a known candidate of 14.31 days ([Pope et al. 2016](https://arxiv.org/abs/1606.01264)). De Leon et al. (2021) took sharp images and a spectrum of it. Two longer dips lie 936.60 days apart. All years with much weight give the planet about as much light as Earth.

**EPIC 211351097.** Dholakia et al. (2020) had both dips of this star and found years between 52 and 156 days possible. Since then TESS has watched some of the dates. With its light, 53.02 days holds 75% of the weight, up from 16%.

## 9. Signals that we do not count

Table 8 in the appendix lists 17 signals that failed one of our tests. Two of them deserve a second look.

- **EPIC 211828663, 43.37 days.** Four dips fit this clock. The planet would get 1.4 times as much light as Earth. The signal passed the second check at 7.9σ, but it reaches only 6.1σ in our own pixels, just below the limit of 6.2σ. Gaia splits the star into two of similar brightness, 0.4″ apart, so the planet would be larger than the 2.2 Earth radii that we measure.
- **EPIC 211754117, 65.72 days.** The star has candidates with years of 13.80 days ([Dattilo et al. 2019](https://doi.org/10.3847/1538-3881/ab0e12)) and 24.31 days (Santoni 2026). Three dips fit a third planet. They passed the second check at 6.3σ, but reach only 4.5σ in our own pixels. The volunteer zoo3hans had noted one of the three [on October 11, 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fd0cd5d55a0c7ea20001dc), with another year.

**A riddle.** EPIC 212008913 is a red dwarf with 27% of the radius of the Sun, 590 light-years away. It dimmed three times by 5 to 7.5%, each time for about three hours: on May 11, 2015 and on June 21 and 23, 2018. All versions of the light show it. A body of about seven Earth radii could do that, or a small star that covers only the edge of this one. But no common clock fits. Its distance and its motion across the sky are close to those of the Beehive cluster. We do not know what it is.

## 10. Corrections to the first three papers

After the first three papers came out, we learned the following. New versions of all three have these corrections now, and more small ones. The page of the survey on GitHub lists them too.

- **Marion-1.** A second analysis makes both candidates larger: 1.56 instead of 1.33 Earth radii for Marion-1 b and 1.75 instead of 1.56 for Marion-1 c. The light of a neighbor star had hidden a part of the dips. The forecast for 2027 is wider than we first said.
- **Sizes of the K2 candidates.** In the published EVEREST light the dips of the first three papers are 10% to 15% shallower than in our own light. With those depths the planets would be 5% to 8% smaller.
- **23 candidates were seen before us.** Volunteers, two theses and one independent searcher had 23 of our 227 candidates first, four of them only probably. Three of the 23 are in this paper. Each paper names its own, and the table `candidates.csv` on GitHub has all.
- **Three candidates are open.** Others had pointed telescopes at the stars of Marion-22 b, 78 b and 81 b before us, and we know of no other reason for that. So somebody may have seen their dips first. The remaining 201 candidates are new as far as we know.
- **EPIC 248527709, 0.903 days.** The volunteer zoo3hans posted this signal in December 2017, before the thesis that the second paper named.
- **The star of Marion-34.** Its other signal, at 12.53 days, comes from the project [exofinder](https://github.com/colindm/exofinder) of the user colindm. The author whom the first paper named checked it again.
- **Candidates that may only graze their stars.** The first versions called the radii of 17 of them lower limits. The radii are the middle of a wide range, so the planets could also be somewhat smaller.
- **Marion-96 b.** Version 1 of this paper said that this signal shows in neither of the two published versions of the light. That was our mistake, because the uncertainty of one measurement had come out four times too large. EVEREST shows it at 7.7σ. Only in K2SFF is it weak, at 1.8σ.
- **Marion-G67 b.** A third dip, on March 12, 2014, makes its year 18.670 days instead of 18.653.

## 11. What could still be wrong

- **Few dips.** Marion-G74 b rests on two transits, and Marion-4 c, G75 b, G76 c and G77 b on three. If two dips come from two different planets, their year is wrong.
- **Moments when the telescope moves.** Three of the 19 single dips fall on such moments. We gave our reasons to trust Marion-4 c, but a new transit would be better than any reason.
- **Hidden stars.** Only two of the stars have sharp images, taken by others: K2-102 and EPIC 211711685. A faint companion within an arcsecond would make the planet larger than we say, and a pair of eclipsing stars could imitate one. The odds in Table 6 allow for both.
- **Shared light.** All checks used the same recorded photons, so they are not fully independent. A second telescope would be.
- **Earlier claims.** Many private searches are posted online every week, and we cannot read them all. Volunteers were first with three of our candidates, and there may be more.

**When to look.** Because K2 came back, most of the next transits are known well. For the six candidates with long years, the uncertainty in 2027 is 19 minutes to two and a half hours, if the year is the one that we give. The data package lists the dates.

## 12. Conclusions

- We found eight planet candidates around eight stars that K2 watched. As far as we know, five are new. Six of the eight have years of 42.6 to 75.7 days or more.
- Marion-4 c, with 1.4 Earth radii, may be a rocky planet in the outer part of the habitable zone of a red dwarf. It rests on three transits, and only the first half of the last one is certain. Its star also has a candidate at the warm edge of that zone.
- Two like dips years apart are a good sign of a planet. In the light of 7,784 stars turned upside down, no pair reaches 6.5σ in both dips.
- Clocks are less safe. Dips of known planets and noise can fall on a false one, so each has to be checked in the raw pixels, together with the pointing of the telescope and with cosmic rays.
- With the first three papers, the survey now lists 227 candidates around 205 stars. As far as we know, 201 of them are new. None is confirmed.

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Marion Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Another instance of the same model carried out the second checks. It may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for the K2 and TESS data, the ESA Gaia archive, and 2MASS. The whole survey is public at [github.com/ogienet/marion-survey](https://github.com/ogienet/marion-survey): all candidates, light curves, tables, figures and code. Marion Survey Data Release 4, which goes with this paper, holds every single dip of the planets with long years, the years that remain, the results of the checks, the noise tests, the fake planets and the next transits.

**Acknowledgments.** This work uses data from the Kepler, K2 and TESS missions, which were funded by NASA’s Science Mission Directorate and obtained from the MAST archive at the Space Telescope Science Institute; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; and from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and the National Science Foundation. It made use of the NASA/IPAC Infrared Science Archive, the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, all operated by Caltech under contract with NASA. We thank the volunteers of Planet Hunters and Exoplanet Explorers, and ProtoJeb21, whose public lists go deeper than most papers. Software: astropy, batman, matplotlib, numba, numpy, pandas, scipy and TRICERATOPS.

## Changes in version 4

- **Marion-G75 b.** A volunteer had marked it before us, at half its year. Section 5 gives the credit, and we no longer count the candidate as new.
- **Small planets with little light.** Section 7 said that Marion-4 c would be the sixth of its kind. Whether a few known planets belong to this kind depends on the study, so the text now gives the values that differ.
- **Credit.** Version 3 named Ivan as another finder of Marion-133 b. That is Dolorous_Edd. And zoo3hans had noted one dip of EPIC 211754117 in 2016.
- **Figure 4.** Its key called all eight candidates new. Now it says “this paper”.
- **Counts.** 23 of the 227 candidates of the survey had been seen before us, not 21. The other new case is Marion-111 b of the second paper. Three more are open. So 201 are new as far as we know, not 206.

No candidate was added or removed, and no measured number changed.

## Changes in version 3

- **Title and words.** Nobody has confirmed any of these candidates, so the title and Sections 7 and 8 now say “candidate”.
- **Credit.** Dolorous_Edd had noted Marion-133 b and one dip of Marion-4 c in October 2016, and both dips of the outer candidate of EPIC 211711685 in April 2018. We no longer count Marion-133 b and Marion-4 c as new. Table 7 names three more volunteers.
- **Second check.** Three of the eight known signals in its lists are candidates and not planets, and most of the false signals were easy to turn down.
- **Marion-133.** The star may be double.
- **Marion-G74 b, G76 c and G77 b.** For G74 b and G77 b the text now says what fits less well. For G76 c a year of 45.8 days is ruled out.
- **Counts.** 206 of the 227 candidates of the survey are new as far as we know.

## Changes in version 2

- **Lists.** Section 5 names the two large lists that we could not check.
- **Corrections.** Section 10 now has the new sizes of the two candidates of Marion-1, the note on the sizes of the K2 candidates and the new year of Marion-G67 b. It takes back what version 1 said of Marion-96 b.

## Appendix: signals that we do not count

**Table 8. Signals set aside.** Each one failed at least one test after the search or did not go through all of them. Some may still be planets. A few lay below the limits of the search, but we looked at them because they seemed promising.

| Star | Year (days) | Dips | Why |
| --- | --- | --- | --- |
| EPIC 201542987 | 9.97 | 8 | Star of Marion-G45. Doubtful in the second check: the light may be lost on a star 5″ away |
| EPIC 211496287 | 56.03 | 3 | 1.7σ in our own pixels |
| EPIC 211539617 | 77.07 | 3 | 2.2σ in our own pixels |
| EPIC 211539998 | 36.29 | 6 | Score of 7.1 in the search, where the limit is 8. 5.6σ in our own pixels. Not sent to the second check |
| EPIC 211694226 | 58.67 | 4 | Score of 7.3 in the search, where the limit is 8. 5.0σ in our own pixels, where the limit is 6.2σ. Doubtful in the second check. The star has a listed candidate with a year of 1.92 days |
| EPIC 211754117 | 65.72 | 3 | 4.5σ in our own pixels, where the limit is 6.2σ. See Section 9 |
| EPIC 211797214 | 9.69 | 8 | Star of Marion-72. 3.6σ in our own pixels |
| EPIC 211808916 | 39.85 | 5 | Score of 7.1 in the search, where the limit is 8. Doubtful in the second check |
| EPIC 211828663 | 43.37 | 4 | 6.1σ in our own pixels, where the limit is 6.2σ. See Section 9 |
| EPIC 211880704 | two dips | 2 | Doubtful in the second check: the first dip is a sudden drop that lasts 15 hours |
| EPIC 211930819 | 34.28 | 3 | 2.2σ in our own pixels |
| EPIC 212013648 | 54.22 | 3 | 4.7σ in our own pixels, and the first dip is missing there |
| EPIC 212087708 | two dips | 2 | 6.1σ for the weaker dip, below the limit of the search. Turned down in the second check: the second dip is a jump in the light |
| EPIC 212620106 | 33.61 | 5 | 3.1σ in our own pixels |
| EPIC 228851078 | 3.10 | 16 | Star of Marion-110. The year is so close to the 3.27 days of Marion-110 b that two planets could hardly be stable there |
| EPIC 246131569 | 0.42 | many | Star of Marion-G61. 2.4σ in our own pixels |
| EPIC 246691190 | 14.75 | 5 | Star of Marion-G51. 3.1σ in our own pixels |

## References

- Aigrain, S., Parviainen, H., & Pope, B. J. S. 2016, K2SC. [arXiv:1603.09167](https://arxiv.org/abs/1603.09167)
- Berger, T. A., et al. 2018, revised radii of Kepler stars and planets with Gaia Data Release 2. [arXiv:1805.00231](https://arxiv.org/abs/1805.00231)
- Cadieux, C., et al. 2024, new masses and radii of the planets of LHS 1140. [arXiv:2310.15490](https://arxiv.org/abs/2310.15490)
- Cao, E. B. 2026, a catalog of 32,651 TESS signals (files closed to readers). [doi:10.5281/zenodo.24233587](https://doi.org/10.5281/zenodo.24233587)
- Castro-González, A., et al. 2021, the K2-OjOS project: planets and candidates in K2 campaigns 5, 16 and 18. [arXiv:2109.03346](https://arxiv.org/abs/2109.03346)
- Dattilo, A., et al. 2019, identifying exoplanets with deep learning II, K2 candidates. [doi:10.3847/1538-3881/ab0e12](https://doi.org/10.3847/1538-3881/ab0e12)
- de Leon, J. P., et al. 2021, 37 new validated planets in overlapping K2 campaigns. [arXiv:2108.05621](https://arxiv.org/abs/2108.05621)
- del Alcázar, M., del Ser, D., & Fors, O. 2021, TFAW K2 survey: an insight into a few hundreds of new Earth-sized planetary candidates. [doi:10.5281/zenodo.4728131](https://doi.org/10.5281/zenodo.4728131)
- Dholakia, S., Dholakia, S., Mayo, A. W., & Dressing, C. D. 2020, periods of long-period planets in six systems observed by K2 during multiple campaigns. [arXiv:1912.04287](https://arxiv.org/abs/1912.04287)
- Dittmann, J. A., et al. 2017, a rocky planet of the star LHS 1140. [arXiv:1704.05556](https://arxiv.org/abs/1704.05556)
- Exoplanet Explorers volunteers 2017, remarks on signals of K2. [zooniverse.org](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk)
- Gaia Collaboration 2016, the Gaia mission. [arXiv:1609.04153](https://arxiv.org/abs/1609.04153)
- Giacalone, S., et al. 2021, TRICERATOPS. [arXiv:2002.00691](https://arxiv.org/abs/2002.00691)
- Hidalgo Soto, D. 2020, detection and characterization of exoplanets with space telescopes, PhD thesis (in Spanish), Universidad de La Laguna. [riull.ull.es](https://riull.ull.es/xmlui/handle/915/24297)
- Howell, S. B., et al. 2014, the K2 mission. [arXiv:1402.5163](https://arxiv.org/abs/1402.5163)
- Jing, Y., et al. 2025, binary stars in LAMOST spectra. [VizieR J/ApJS/277/15](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/277/15)
- Kopparapu, R. K., et al. 2014, habitable zones and the mass of the planet. [arXiv:1404.5292](https://arxiv.org/abs/1404.5292)
- Kovács, G. 2020, more planetary candidates from K2 campaign 5. [arXiv:2008.10075](https://arxiv.org/abs/2008.10075)
- Kruse, E., et al. 2019, new planet candidates in K2 campaigns 0 to 8. [arXiv:1907.10806](https://arxiv.org/abs/1907.10806)
- LaCourse, D. M., & Jacobs, T. L. 2018, single transits and eclipses observed by K2. [arXiv:1802.05823](https://arxiv.org/abs/1802.05823)
- Luger, R., et al. 2018, EVEREST. [arXiv:1702.05488](https://arxiv.org/abs/1702.05488)
- Mann, A. W., et al. 2017, seven transiting planets in the Praesepe cluster. [arXiv:1609.00726](https://arxiv.org/abs/1609.00726)
- Pecaut, M. J., & Mamajek, E. E. 2013, colors and temperatures of dwarf stars. [arXiv:1307.2657](https://arxiv.org/abs/1307.2657)
- Peyton, J. 2026a, The Marion Survey: rocky planet candidates around red dwarfs, with Data Release 1 (first paper). [alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates)
- Peyton, J. 2026b, The Marion Survey II: planet candidates around orange and sun-like stars watched by K2, with Data Release 2 (second paper). [alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2)
- Peyton, J. 2026c, The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2, with Data Release 3 (third paper). [alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2)
- Pope, B. J. S., Parviainen, H., & Aigrain, S. 2016, transiting exoplanet candidates from K2 campaigns 5 and 6. [arXiv:1606.01264](https://arxiv.org/abs/1606.01264)
- ProtoJeb21 2021, list of K2 planet candidates, April 2021. [forum.kerbalspaceprogram.com](https://forum.kerbalspaceprogram.com/topic/201407-wip-kopernicus-1122-citizen-science-planet-pack/)
- Santoni 2026, two new small transiting planet candidates from a joint search of K2 campaigns 5, 16 and 18. [doi:10.5281/zenodo.25024946](https://doi.org/10.5281/zenodo.25024946)
- Skrutskie, M. F., et al. 2006, 2MASS. [doi:10.1086/498708](https://doi.org/10.1086/498708)
- Torres, G., et al. 2015, twelve small Kepler planets in the habitable zone. [arXiv:1501.01101](https://arxiv.org/abs/1501.01101)
- Torres, G., et al. 2017, small Kepler planets in or near the habitable zone. [arXiv:1711.01267](https://arxiv.org/abs/1711.01267)
- Vanderburg, A., & Johnson, J. A. 2014, K2SFF. [arXiv:1408.3853](https://arxiv.org/abs/1408.3853)
- Zink, J. K., et al. 2020, Scaling K2 II: a planet candidate catalog of campaign 5. [arXiv:2001.11515](https://arxiv.org/abs/2001.11515)
