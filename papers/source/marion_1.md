# The Marion Survey: rocky planet candidates around red dwarfs

Version 5, December 27, 2026 · Jason Peyton (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144))

Marion Survey, Long Beach, California · ogiebo@gmail.com

This version corrects the first four, posted from December 24 to 26. The candidates and their numbers are the same. Others had seen nine of them before us, and Section 4 names them. Marion-22 b no longer counts as new either, because others may have seen it too. Lists near the end say what changed.

## Abstract

We report 84 planet candidates around 73 red dwarfs from the Marion Survey, 79 of them new as far as we know. Others had seen four of them before us, one of them probably. One more is open: a large telescope had already looked at its star, so others may have seen its dips. The survey is a search of the light of more than 102,000 red dwarfs that TESS, K2 and Kepler recorded. Of the 84, 62 have radii of 1.6 Earth radii or less, so they may be solid rock. At least three of the 62 may be larger than that: one may only graze its star, the star of another is young and probably wider than we assume, and a third may circle the fainter companion of its star. Some of the others belong to close pairs of stars and could be larger as well. We joined all years of a star’s data in step, which brings out dips too weak for a single month. Every signal was measured again from raw pixels and tested against neighboring stars. Another copy of the AI model that ran the search then measured them once more, mostly without knowing our results, and passed none of the 32 false signals that we had planted. We rate the evidence strong for 27 candidates, fair for 25 and thin for 32. Our guess is that noise accounts for about one in ten. Pairs of eclipsing stars should explain only one or two, but about one planet in ten may circle an unseen companion of its star and be larger than we say. Five candidates get about as much light as Earth. The best of them is Marion-3 b (EPIC 212609826), with 1.64 Earth radii, an orbit of 18.0 days and 77% of Earth’s light. The nearest system, Marion-1 (TIC 42515308), lies 17.9 parsecs away. Its two candidates have radii of 1.56 and 1.75 Earth radii, and their transits do not keep a strict clock. Those of b run up to half an hour late, while those of c shift the other way by about ten minutes. If the two pull on each other, they have about 3 and 6 Earth masses, and in July 2027 the transits of b should most likely run 53 minutes late, though the forecast still has a wide range. A separate list holds 42 candidates that are probably too large to be rock, 37 of them new as far as we know. None of the candidates is confirmed.

## 1. Introduction

Red dwarfs are the most common stars, and small planets are common around them. [Dressing & Charbonneau (2015)](https://arxiv.org/abs/1501.01623) estimated 2.5 planets of 1 to 4 Earth radii per red dwarf with periods below 200 days. For the smaller red dwarfs, [Gillis et al. (2026)](https://arxiv.org/abs/2602.23364) found about one planet larger than Earth per star, at periods under 30 days.

Small stars also make small planets easier to see. An Earth-size planet blocks 0.13% of the light of a star with a quarter of the Sun's radius, sixteen times the share it blocks of the Sun. The habitable zone of such a star lies close in, at periods of about 13 to 55 days, so a planet there crosses often.

Most of these planets have still not been found. TESS has recorded nearly every red dwarf near the Sun since 2018, but in pieces of about a month that are spread over years. The dips of a small planet are usually too weak to stand out in one piece. They add up only when all years are joined in step, which takes hundreds of thousands of trial periods for each star. Most published searches have worked sector by sector, joined only part of the data, or stopped near TESS magnitude 13.5 ([Kunimoto et al. 2022](https://arxiv.org/abs/2112.02176); [Eschen & Kunimoto 2024](https://arxiv.org/abs/2406.06688)). Several searches from 2026 went deeper, and Section 8 compares them with ours.

Planets up to about 1.6 Earth radii can be solid rock. Most larger ones are too light for that ([Rogers 2015](https://arxiv.org/abs/1407.4457)). Our goal was to find candidates below that limit, above all in the habitable zone.

We call the search the Marion Survey and number its candidate stars. Marion-1 to Marion-10 are the most telling systems of the first round of the search, and Marion-11 to Marion-49 follow by strength of evidence. Marion-50 to Marion-77 come from the second round, again by strength. Marion-10 b, 11, 50, 52, 75 and G21 are missing because others had listed those signals first (Section 4). The planets of a star carry the letters b, c and d in order of period. The letters are only labels here: they do not mean that a planet is confirmed. Candidates that are probably too large to be rock are listed apart, as Marion-G1 and onward.

## 2. Data

**Table 1. Data sets.** All of them are public.

| Data                                                                                  | What we used                                                                                                                                                                                           | What for                                                            |
|-----------------|------------------------------------|--------------------|
| TESS images ([Ricker et al. 2015](https://arxiv.org/abs/1406.0151))                   | Raw full-frame images of sectors 1 to 111, July 2018 to December 2026                                                                                                                                  | Our own light curves, the search, and pictures of the missing light |
| Other teams' TESS light curves                                                        | SPOC and TESS-SPOC ([Caldwell et al. 2020](https://arxiv.org/abs/2011.05495)) and QLP ([Huang et al. 2020](https://arxiv.org/abs/2011.06459))                                                          | Part of the search (TESS-SPOC, for 40,316 stars), and a second set of light curves for the checks                           |
| K2 ([Howell et al. 2014](https://arxiv.org/abs/1402.5163))                            | Campaigns 0 to 18, 2014 to 2018: EVEREST ([Luger et al. 2018](https://arxiv.org/abs/1702.05488)) and K2SFF ([Vanderburg & Johnson 2014](https://arxiv.org/abs/1408.3853)) light curves, and raw pixels | The K2 search and its checks                                        |
| Kepler ([Borucki et al. 2010](https://doi.org/10.1126/science.1185402))               | Light curves and raw pixels of the original field, 2009 to 2013                                                                                                                                        | The Kepler-field search and its checks                              |
| Gaia DR4 ([data release](https://www.cosmos.esa.int/web/gaia/data-release-4)) and DR3 | Positions, motions, distances and colors, and single brightness measurements of neighboring stars                                                                                                      | Star properties, and ruling out neighbors                           |
| ZTF DR23 ([Masci et al. 2019](https://arxiv.org/abs/1902.01872))                      | Light curves of neighboring stars                                                                                                                                                                      | Ruling out neighbors                                                |
| 2MASS ([Skrutskie et al. 2006](https://doi.org/10.1086/498708))                       | Brightness in the infrared Ks band                                                                                                                                                                     | Star radii and masses                                               |
| LAMOST ([Data Release 12](https://www.lamost.org/dr12/)) | Three spectra of Marion-18 | Its speed along our line of sight |

Star radii and masses follow from the absolute Ks brightness, with the relations of [Mann et al. (2015)](https://arxiv.org/abs/1501.01635) and [Mann et al. (2019)](https://arxiv.org/abs/1811.06938). We give both an error of 4%. Temperatures come from the TESS Input Catalog for TESS stars and from the Gaia color for K2 and Kepler stars. The catalog has none for Marion-1 and Marion-12, so there we took 3,270 K and 3,570 K from a straight-line rule in the radius of the star.

## 3. Transit search

**Stars.** We searched in two rounds. The first took 52,290 TESS stars and the smaller K2 red dwarfs, those up to 0.46 Sun radii. It gave Marion-1 to Marion-49 and Marion-G1 to Marion-G12. The second took 11,756 more TESS stars, the larger K2 red dwarfs and the field of the original Kepler mission, and gave the rest. Table 2 lists the five parts. The TESS stars come from the red dwarfs of the TESS Input Catalog ([Stassun et al. 2019](https://arxiv.org/abs/1905.10694)) within about 150 parsecs, brighter than magnitude 16 and smaller than 0.40 Sun radii. That is about 295,000 stars. About 10,600 of the stars that we searched are not on that list, among them nearby red dwarfs that the catalog lacks. We ranked them by how easily a small planet would show and searched from the top. The first part holds 97% of the listed stars within 15 parsecs, 91% of those at 25 to 40 parsecs and 12% of those at 80 to 100. The K2 and Kepler stars are the red dwarfs that those missions recorded, up to 0.63 Sun radii.

**Table 2. The stars searched.** Follow-ups are unlisted signals that we tested further, as Section 4 describes. Finds count the signals of both lists in this paper.

| Search                 | Stars  | Magnitude, median | Star radius, median | Distance, median (pc) | Periods (days) | Repeating signals | Follow-ups | Finds |
|----------|-------|----------|--------|---------|--------|---------|--------|-------|
| TESS, first part       | 52,290 | 13.6              | 0.29                | 59                    | 0.35 to 65     | 20,578            | 214        | 44    |
| TESS, second part      | 11,756 | 14.0              | 0.33                | 83                    | 0.35 to 65     | 4,504             | 53         | 9     |
| K2, smaller red dwarfs | 27,225 | 16.3              | 0.34                | 174                   | 0.4 to 42      | 3,748             | 55         | 24 |
| K2, larger red dwarfs  | 20,914 | 15.5              | 0.54                | 249                   | 0.4 to 42      | 1,777             | 86         | 48 |
| Kepler field           | 3,945  | 15.9              | 0.50                | 225                   | 0.35 to 150    | 315               | 8          | 1     |

The rows add up to 116,130 stars, and about 1,000 may stand in two rows. Of the K2 stars, 12,776 were too faint or too restless to show a planet of 1.5 Earth radii even at a one-day period, and we did not search them further. That leaves more than 102,000 different red dwarfs searched.

**TESS light curves.** For 40,316 stars of the first part we used NASA's TESS-SPOC light curves of sectors 1 to 86, where they exist. All other stars, and later sectors of many of these, we measured ourselves in the full-frame images, in round apertures of 1.1, 1.6 and 2.2 pixels radius, and kept the aperture with the least noise in each sector. The sky level comes from the faint pixels around the star. From both kinds of light we removed flares and the waves of fast rotation, then divided out a stiff spline. Its knots are at least 0.3 days and 2.6 transit lengths apart, so that a dip survives. Points are averages of 10 minutes, or 30 minutes in the first two years, when images were taken less often. Moments when a whole detector was restless count for less. TESS pixels are 21 arcseconds wide and collect the light of neighbors, so every dip was scaled up to the light that the star alone should give.

**K2 and Kepler light curves.** For K2 we used two published versions of the light curves, EVEREST and K2SFF, and a signal had to show in both. For the Kepler field we used NASA's corrected light curves of all quarters. All were cleaned with the same kind of spline.

**The search.** All sectors, campaigns or quarters of a star were searched together, so that dips years apart add up. We fitted boxes of transit length to every trial period and start time ([Kovács et al. 2002](https://arxiv.org/abs/astro-ph/0206099)). The period steps are so small that neighboring trials drift apart by no more than one transit length over the whole data set, which takes about 350,000 trial periods for a TESS star. The score S of a signal is its signal-to-noise ratio divided by a factor for slow noise: how much more the light scatters over one transit length than single points suggest. A signal that was found was masked and the star searched again, up to four times.

**From signals to follow-ups.** In the first TESS part, 1,371 signals reach our main limit, S = 7.8 with at least nine dips, and 365 of them pass the automatic cuts on length, depth and shape. Among the 365 are 67 known planets, 98 published candidates, 11 known false positives, 60 signals that appear only in raw detection lists, and 32 on stars listed with another period. For the other 97 we knew of no mention. We also followed up weaker signals, because planets in the habitable zone give few dips. In K2, 499 signals passed in both light curve versions, and most of them were already published.

**Test on known planets.** The first TESS part holds 120 confirmed planets that should be within reach. The search found 114 of them. In the smaller K2 red dwarfs it found 46 of 49 known planets and 55 of 68 published candidates. Two of the three missed planets are K2-146 b and c, whose dips run hours early and late. In the Kepler field it found 99 of 105 confirmed planets, among them Kepler-1649 c and Kepler-186 b to e.

**Test on fake planets.** We put 5,000 fake planets of 0.7 to 2.2 Earth radii into the real light curves of the first TESS part and searched them in the same way. We found 34% of them. Table 3 shows how the share depends on size and period. For planets of 0.9 to 2.2 Earth radii in the habitable zone it is 14%.

**Table 3. Share of fake planets found, in percent.** First TESS part.

| Radius (Earth = 1) | 0.25 to 1 day | 1 to 3 days | 3 to 8 days | 8 to 15 days | 15 to 35 days |
|----------------|------------|-----------|-----------|------------|-----------|
| 0.7 to 1.0         | 11            | 4           | 4           | 1            | 2             |
| 1.0 to 1.25        | 27            | 19          | 11          | 3            | 5             |
| 1.25 to 1.6        | 47            | 47          | 30          | 17           | 8             |
| 1.6 to 2.2         | 60            | 78          | 59          | 41           | 25            |

**Test on noise.** We shuffled the light of 19,996 TESS stars in blocks of about a day and searched it again. Two signals reached the main limit, against 138 in the real light of the same stars. For K2 we searched light curves that were turned upside down or shuffled. In the smaller red dwarfs, 16 upside-down and 39 shuffled signals reached S = 7.5 in both versions, against 226 real ones. In the larger ones, five upside-down signals did. A later count for the third paper, with its own cuts, has 13 and seven (`noise_test.csv` in Data Release 3). The shuffled light gave none above S = 7 at periods under ten days. At longer periods it gave 17, mostly where deep dips of known planets and eclipsing stars happened to line up. In the Kepler field, noise makes 12 to 19 signals above S = 7, most of them with periods over 30 days. We therefore claim none of the four signals near S = 7.1 that we saw in habitable zones there.

## 4. Vetting

Each signal that passed the automatic cuts went through the tests below. A signal that clearly failed one was dropped.

-   **The dip is in the raw images, and on this star.** We measured each star a second time from the raw pixels of all its sectors, with separate code. We also made pictures of the light that goes missing during the dips. The missing light had to fall on the star.

-   **No neighbor explains it.** We tested every Gaia star close enough and bright enough to cause the dip. We folded its own brightness measurements from Gaia DR4 and ZTF on the period and looked for an eclipse of the depth it would need. For a few candidates a neighbor stays possible (Section 8).

-   **Another team's light curve shows it.** For TESS we used SPOC, TESS-SPOC and QLP light curves. For 35 of our 53 TESS candidates, TESS-SPOC light had been part of the search, so for these only SPOC and QLP count. For K2 a signal had to appear in both EVEREST and K2SFF. Eight TESS candidates are exceptions. For Marion-41 b, 56 b, G18 b and G20 b we had no other light curve. For Marion-32 b (1.0σ), 35 b (2.2σ), 43 b (2.5σ) and 47 b (2.8σ) the other light shows the dip only weakly.

-   **The shape fits a planet.** The dip had to be no longer than a planet's crossing of a star of this density. Odd and even dips had to be equally deep, with no second eclipse, and early and late years had to agree.

-   **The star's own noise does not do it.** For the main list we shuffled the light of each TESS star, 500 times in the first round and 300 times in the second, and searched it again in the same way. For 37 of the 40 candidates no shuffle gave a signal as strong. Marion-6 c was matched 23 times, Marion-7 c 16 times and Marion-37 b twice. The second paper of this survey (Peyton 2026b) was stricter in one case. It dropped a signal of TIC 53787276 that one of 500 shuffles matched and that was weak in the raw images too. If a match in the shuffles were enough, these three would not be on the list either. We keep them because their names are in use, but the reader should doubt them, above all Marion-6 c.

-   **No other star keeps the same clock.** For every K2 candidate of the second round we folded the light of 280 to 1,949 other red dwarfs of the same campaign on the same period and start time. Taken together, they showed nothing beyond noise. For the K2 candidates with at most 13 transits we also looked at each dip by itself. No more than 4% of the other stars dimmed at the same moment, except at one of the five dips of Marion-G2 b, where 5% did.

**Second check.** A separate instance of the same AI model wrote its own code and measured the signals again from the raw pixels. We hid 32 false signals and 5 known planets among them without saying so. It passed all five planets, though it recognized two of them, and none of the false signals. In the second round it also turned down 10 of the 82 signals that we had let through. Two of those come from other stars nearby, and two are pairs of stars. This paper holds only signals that it confirmed. One of them, Marion-64 b, it had found by itself. For 19 K2 signals of the second round the check was not fully blind, because a list of running programs had shown the checker that we had already fitted them. For Marion-9 and Marion-27 it noted a faint neighbor that TESS cannot separate from the star. Gaia's measurements show no eclipse of the neighbor of Marion-27. For the one of Marion-9 they are too few to settle it (Section 5). The checker may share blind spots with us, and it used the same recorded images.

**Evidence grades.** We grade each candidate by five checks. Strong means that all five are passed, fair means four, and thin means three or fewer.

**Table 4. The five checks behind the grades.**

| Check                                       | TESS                                         | K2                                                           |
|--------------------------|----------------------|------------------------|
| 1\. Strength in the search                  | Score of 7.8 or more with at least nine dips | 8.3σ or more in EVEREST or K2SFF                             |
| 2\. Our second measurement, from raw pixels | 7σ or more                                   | 7σ or more                                                   |
| 3\. Independent light                       | 5σ or more in another team's light curve that we had not searched | Seen again in a second campaign, or 10σ in both measurements |
| 4\. Second check                            | Confirmed                                    | Confirmed                                                    |
| 5\. Strength in the second check            | 7σ or more                                   | 7σ or more                                                   |

We lowered five grades by hand. Marion-45 b is thin because the light of its star swings far more than the dips, and Marion-18 b because TESS sees its dips much deeper than K2 does. Marion-7 c is fair because of the 16 matches in the shuffled light, Marion-G23 b because its odd and even dips differ a little, and Marion-29 b because the plain aperture of the second check shows it at only 3.4σ. The one candidate from the Kepler field, Marion-G31 b, is thin because it rests on a single quarter.

**The odds of a false planet.** A dip can come from something other than a planet of the star that we name. We worked out the odds of that for every candidate with the program TRICERATOPS, version 1.1.0 ([Giacalone et al. 2021](https://arxiv.org/abs/2002.00691)). It compares the folded dip with the dips that planets and pairs of eclipsing stars would make on the star itself, on an unseen companion, or on a faint star behind it. We gave it our folded light, the radius, mass, temperature and distance of the star, and the number of Gaia stars around it. For a typical candidate the odds of a false planet are 9%. Nearly all of that is the chance that the planet circles an unseen companion of the star, in which case it is larger than we say. A pair of eclipsing stars is much less likely. Added up over the main list, the odds make one such pair and nine planets of a companion. In that list they are highest for Marion-62 b (41%) and Marion-71 b (36%), whose transits may only graze their stars, and below 27% for the others. The list of larger candidates adds one more pair and three planets of a companion, with the highest odds for Marion-G17 b (39%). The program takes every dip to be real, so noise is not in these odds. It is also less reliable below a signal-to-noise ratio of 15, where most of our candidates are, and we gave it no sharp images that could rule out companions. We did not use the odds for the grades. The data tables give them for every candidate.

**Search for earlier reports.** Up to December 23, 2026 we compared every signal with 1,114 lists, papers and data deposits. They include the NASA Exoplanet Archive, the candidate lists of ExoFOP, NASA's tables of repeating signals, catalogs of eclipsing binaries, and recent searches posted on arXiv, Zenodo and GitHub. On December 24 we also searched the full text of 60 papers on planets of red dwarfs for the names of all our stars. Two sources came to our notice after we had numbered the lists but before the first version. The thesis of [Hidalgo Soto (2020)](https://riull.ull.es/xmlui/handle/915/24297) has a table of several hundred K2 candidates, and volunteers of Planet Hunters posted others in their [forum](https://talk.planethunters.org/boards/BPH0000007). Six of our signals are in the thesis. Volunteers had posted three of the six before the thesis came out, in that forum or in the one of Exoplanet Explorers (Table 11). We took all six off our lists, and their names will not be used again. They also show that the search works, because someone else had found the same dips in other light curves. Signals that others had reported first are in the appendix, with credit. Dai & Dai ([2026](https://doi.org/10.5281/zenodo.25390960)) have the signals of Marion-27 b and Marion-G9 b among those that they set aside. Twelve of our candidates do appear among the 145,074 raw signals in the automatic list of [Crockett (2026)](https://doi.org/10.5281/zenodo.23934729), which makes no claim about them: Marion-6 b, 8 b, 9 b, 25 b, 27 b, 31 b, 32 b, 34 b, 45 b, 47 b, G5 b and G9 b. Marion-19 b, 22 b and 32 b are also among the raw signals in the files of Derek Gathright's project [Transit Trials](https://github.com/derek/transit-trials) (files of November 25 to 27, 2026). Marion-19 b and 32 b failed the program's own tests, the signal of Marion-22 b is only the fifth strongest at its star, and we found no claim about any of the three there. The stars of Marion-28 and Marion-35 are on a list of 872,720 stars by [Kostov et al. (2025)](https://arxiv.org/abs/2506.05631), whose program saw dips in their TESS light that look like eclipses. The list gives no periods and was not checked, and its authors expect that most of its stars are not eclipsing pairs. We searched NASA's light of our two stars for deep dips that repeat and found none. At Marion-35, dips of 2% would have stood out at periods of up to eight days, and at Marion-28 dips of 3% at up to four days (`tess_light_of_flagged_stars.csv` in Data Release 2). Two lists and one page are closed to us: 220 K2 candidates of del Alcázar et al. ([2021](https://doi.org/10.5281/zenodo.4728131)), 32,651 TESS signals of Cao ([2026](https://doi.org/10.5281/zenodo.24233587)), and the page of A. Paliwal on EPIC 220266255. So more of our candidates may have been reported before. The public files of Kapoor (2026), which we have read by now, name none of the stars on our two lists of candidates.

**Candidates that others saw first.** Nine candidates of this paper had been seen by others before us. We learned of the first one before version 2 of this paper and of the others after it, from the forums of the volunteers, from two theses and from a file on ExoFOP. The nine keep their numbers, because the numbers are in use. But we do not count them as new, and the credit for seeing them first belongs to these people:

- **Marion-10 c:** probably the volunteer ProtoJeb21, whose [forum post of April 2021](https://forum.kerbalspaceprogram.com/topic/201407-wip-kopernicus-1122-citizen-science-planet-pack/) lists the star with the number and kind of its planets, but without their periods. The list fits this one.
- **Marion-56 b:** the volunteer creatiive, on October 13, 2026, in the [forum of Planet Hunters TESS](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4154908?comment=6780005), with 0.3993 days.
- **Marion-57 b:** the volunteer Vidar87, on September 10, 2017, in the [forum of Exoplanet Explorers](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/434781?comment=725501), with 19.29 days.
- **Marion-72 b:** Jerome Pitogo de Leon, in his [thesis](https://doi.org/10.15083/0002006678) of March 2021 at the University of Tokyo, as a candidate with 4.110 days and 1.3 Earth radii.
- **Marion-G10 b:** volunteers of Exoplanet Explorers, in April 2017. They marked a [signal with 7.54 days](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7654849) that the project had shown them as a possible transit, benodo11 and GilM first.
- **Marion-G11 b:** Vidar87, on [September 4, 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=718693), with 7.03 days.
- **Marion-G12 b:** Hrafn N. Holger Weishaupt, in his [master's thesis](https://lnu.diva-portal.org/smash/get/diva2:1270701/FULLTEXT01) of June 2018 at Linnaeus University in Sweden, as a weak candidate with 1.86 days.
- **Marion-G14 b:** Marc Faschian, on December 12, 2026, in a [vetting sheet on ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=178447739), as a planet candidate with 2.2022 days and 2.3 Earth radii. The sheet is a file on the page of the star and no entry in the lists there, so our comparison had missed it.
- **Marion-G38 b:** Vidar87, on [August 29, 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/785/264508?comment=713525), with 1.949 days.

**One more is open.** ExoFOP has sharp images of the star of Marion-22 b from a large telescope, taken in January 2025 (Section 5). Astronomers seldom take such images without a reason, so others may have seen its dips before us. We do not count Marion-22 b as new either.

## 5. The candidates

The main list holds 84 candidates around 73 stars that lie 18 to 298 parsecs away. Their periods run from 0.40 to 26.7 days. 62 have radii of 1.6 Earth radii or less. One of them, Marion-62 b, may only graze its star, and its radius of 1.47 (+1.16, −0.37) is very uncertain. Another, Marion-37 b, measures 1.58, but its star is young and probably wider than we assume. The planet would then have 1.74 to 1.82. A third, Marion-44 b, would have 2.4 if it circles the companion of its star. Others, such as Marion-18 b, belong to close pairs of stars and could be larger as well. 19 lie between 1.6 and 1.85, and the other three are larger but share their star with a smaller candidate. Twelve circle their star in less than a day. Ten of the stars have more than one candidate on this list, and 11 have another planet or candidate, at another period, that others had found before. Table 5 gives positions and periods, Table 6 the stars and planet sizes, Figure 1 the transits, and Figure 2 the size of each planet against the light it gets.

**Table 5. Positions and timing.** Magnitudes are in the TESS band for TIC stars and in the Kepler band for EPIC stars. Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. The last column counts the transits with usable light: in the search for TIC stars, in the raw pixels for EPIC stars. Positions are for epoch 2000 (TIC stars) and for 2016 or 2017.5 (EPIC stars). The data package gives the epoch of each.

| Name | Star | RA (°) | Dec (°) | Mag | Period (days) | Mid-transit (BJD − 2,450,000) | Transits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-1 b | TIC 42515308 | 228.6237 | −57.8888 | 11.2 | 4.868470(16) | 10498.9306(29) | 33 |
| Marion-1 c | TIC 42515308 | 228.6237 | −57.8888 | 11.2 | 6.519824(15) | 10501.7553(20) | 28 |
| Marion-2 b | EPIC 212792259 | 201.6508 | −5.7719 | 16.0 | 2.719806(14) | 7288.6005(39) | 52 |
| Marion-2 c | EPIC 212792259 | 201.6508 | −5.7719 | 16.0 | 5.663624(19) | 7286.9210(18) | 26 |
| Marion-2 d | EPIC 212792259 | 201.6508 | −5.7719 | 16.0 | 13.847318(85) | 7743.5010(32) | 10 |
| Marion-3 b | EPIC 212609826 | 199.6731 | −10.3674 | 15.0 | 17.951145(71) | 7292.2460(25) | 9 |
| Marion-4 b | EPIC 211904757 | 130.1467 | 18.7965 | 14.1 | 26.67138(14) | 8101.6791(31) | 8 |
| Marion-5 b | EPIC 210754620 | 66.0878 | 19.1806 | 14.4 | 5.257523(20) | 7827.4472(14) | 29 |
| Marion-6 b | TIC 118391363 | 36.9928 | 25.0480 | 12.3 | 12.250868(75) | 9781.1074(29) | 10 |
| Marion-6 c | TIC 118391363 | 36.9928 | 25.0480 | 12.3 | 25.93834(14) | 9665.248(12) | 5 |
| Marion-7 b | TIC 408128462 | 35.0932 | −8.1403 | 12.7 | 1.5866170(15) | 10147.2851(9) | 59 |
| Marion-7 c | TIC 408128462 | 35.0932 | −8.1403 | 12.7 | 5.0214770(62) | 10162.0166(11) | 16 |
| Marion-8 b | TIC 189017508 | 79.2700 | −17.4289 | 11.7 | 2.7291390(41) | 10651.4849(11) | 59 |
| Marion-9 b | TIC 401854047 | 136.1993 | −48.8567 | 13.3 | 2.0308220(43) | 9788.3409(15) | 94 |
| Marion-9 c | TIC 401854047 | 136.1993 | −48.8567 | 13.3 | 4.117295(12) | 9811.0213(21) | 47 |
| Marion-10 c | EPIC 247094147 | 74.2217 | 18.6138 | 14.1 | 22.5799(29) | 7869.8694(31) | 4 |
| Marion-12 b | TIC 73349772 | 125.5015 | 64.9154 | 12.7 | 0.6385030(22) | 9595.8732(18) | 123 |
| Marion-12 c | TIC 73349772 | 125.5015 | 64.9154 | 12.7 | 4.986949(22) | 9586.0606(21) | 17 |
| Marion-13 b | TIC 287080032 | 243.4543 | 63.6972 | 14.0 | 0.48708850(76) | 9749.3307(9) | 1450 |
| Marion-14 b | TIC 341361718 | 316.2977 | −62.7840 | 13.9 | 3.5961670(68) | 10441.0668(20) | 40 |
| Marion-15 b | TIC 231908128 | 6.3860 | −60.8305 | 13.0 | 2.6522780(42) | 10090.5642(16) | 98 |
| Marion-16 b | TIC 290408720 | 234.7400 | −87.7640 | 13.1 | 1.5042620(37) | 9430.6505(16) | 84 |
| Marion-17 b | EPIC 212433754 | 201.3906 | −14.1562 | 14.9 | 3.660255(14) | 7290.8220(29) | 41 |
| Marion-18 b | EPIC 212092668 | 130.1274 | 21.8800 | 14.4 | 9.831630(44) | 7199.1318(29) | 13 |
| Marion-19 b | TIC 142615362 | 169.8603 | 77.7730 | 13.6 | 0.6538780(19) | 9355.8027(13) | 350 |
| Marion-20 b | EPIC 251557272 | 203.4909 | −2.2222 | 14.5 | 0.4915317(15) | 8213.0516(9) | 133 |
| Marion-21 b | TIC 61817631 | 177.3046 | −44.3265 | 13.2 | 2.7381010(69) | 10438.5700(19) | 61 |
| Marion-22 b | TIC 141866237 | 93.8136 | −76.2652 | 14.8 | 5.596059(16) | 9392.6574(27) | 153 |
| Marion-23 b | TIC 452745545 | 195.7749 | −23.0244 | 13.8 | 1.6584950(39) | 9735.1560(22) | 53 |
| Marion-24 b | EPIC 248760401 | 164.1343 | 9.7226 | 15.0 | 13.2026(17) | 7945.3518(28) | 7 |
| Marion-25 b | TIC 219436593 | 205.7700 | 75.4614 | 12.7 | 6.692343(31) | 9414.4407(16) | 36 |
| Marion-26 b | EPIC 212831789 | 202.8074 | −4.5103 | 16.6 | 1.1141850(36) | 7290.0842(21) | 126 |
| Marion-27 b | TIC 220300268 | 100.0792 | 6.4529 | 11.7 | 2.3005150(92) | 9381.4145(24) | 29 |
| Marion-28 b | TIC 257063375 | 228.3188 | 72.3907 | 14.9 | 4.387496(14) | 9522.0648(22) | 82 |
| Marion-29 b | EPIC 235631020 | 258.9518 | −29.8388 | 15.1 | 3.96154(32) | 7694.7277(18) | 19 |
| Marion-30 b | TIC 308267017 | 52.0302 | −38.9842 | 14.4 | 2.9178560(47) | 10183.5447(15) | 59 |
| Marion-31 b | TIC 199208647 | 333.9127 | 42.0969 | 12.9 | 2.7714480(87) | 9843.3049(22) | 23 |
| Marion-32 b | TIC 207425226 | 242.8569 | 58.5550 | 13.4 | 7.443215(41) | 9722.716(5) | 44 |
| Marion-33 b | TIC 349274775 | 109.2064 | −65.4692 | 15.3 | 0.46360740(37) | 9682.1872(6) | 1866 |
| Marion-34 b | TIC 62236403 | 318.5310 | 49.4097 | 12.8 | 4.252628(16) | 9640.7615(34) | 33 |
| Marion-35 b | TIC 386621619 | 124.1718 | 14.2276 | 13.8 | 2.080802(13) | 9797.2654(24) | 50 |
| Marion-36 b | TIC 350341428 | 84.1954 | −55.3253 | 13.9 | 2.0139070(65) | 9523.0536(48) | 426 |
| Marion-37 b | TIC 360912453 | 307.3103 | −54.9366 | 13.0 | 6.121892(27) | 10523.7080(37) | 21 |
| Marion-38 b | TIC 232563862 | 228.5855 | 67.5529 | 14.6 | 4.054953(11) | 9579.2537(18) | 80 |
| Marion-39 b | EPIC 249693901 | 229.5856 | −19.3107 | 14.8 | 5.61670(86) | 8034.4146(34) | 16 |
| Marion-40 b | EPIC 212017880 | 126.2953 | 20.5508 | 17.5 | 6.381662(25) | 7204.493(3) | 20 |
| Marion-41 b | TIC 32092042 | 58.8076 | −67.8664 | 15.4 | 2.253170(5) | 9649.5383(22) | 413 |
| Marion-42 b | TIC 313307040 | 224.7572 | −52.4896 | 12.4 | 0.47743640(92) | 10135.2512(16) | 259 |
| Marion-43 b | TIC 278802433 | 336.0568 | −40.1129 | 12.8 | 9.489773(48) | 10068.0918(46) | 14 |
| Marion-44 b | TIC 265349929 | 358.3462 | 72.7530 | 13.2 | 22.39748(18) | 9774.0510(34) | 10 |
| Marion-45 b | TIC 408256539 | 70.6202 | −26.2294 | 12.0 | 9.75873(3) | 10369.7288(33) | 13 |
| Marion-46 b | EPIC 211718187 | 134.2327 | 16.1602 | 16.0 | 10.969388(73) | 8137.0911(34) | 18 |
| Marion-47 b | TIC 206601805 | 334.8100 | −20.2880 | 13.2 | 0.7775038(20) | 10062.9904(17) | 118 |
| Marion-48 b | TIC 71347795 | 115.5473 | 70.6299 | 13.9 | 3.010359(31) | 9614.7510(59) | 53 |
| Marion-49 b | EPIC 211521173 | 129.5531 | 13.4376 | 16.6 | 4.77236(14) | 8160.0281(25) | 27 |
| Marion-51 b | TIC 340257259 | 114.8573 | −59.2678 | 14.4 | 0.43326090(56) | 9452.4502(13) | 1509 |
| Marion-53 b | EPIC 211612599 | 132.9084 | 14.7098 | 15.4 | 2.69074(26) | 8134.2484(23) | 30 |
| Marion-54 b | EPIC 212669129 | 207.2506 | −9.0011 | 14.4 | 11.554632(63) | 7295.0923(36) | 13 |
| Marion-55 b | EPIC 212478988 | 202.6799 | −13.1876 | 14.2 | 5.631586(37) | 7286.8892(53) | 26 |
| Marion-56 b | TIC 230112016 | 248.5740 | 71.1221 | 15.1 | 0.39931260(63) | 9754.6339(9) | 1730 |
| Marion-57 b | EPIC 247335183 | 71.6796 | 20.8595 | 14.5 | 19.2945(29) | 7866.1627(36) | 4 |
| Marion-58 b | EPIC 212094353 | 135.6925 | 21.9123 | 13.4 | 1.77662(12) | 8135.4303(16) | 45 |
| Marion-59 b | EPIC 248557884 | 153.6249 | 4.7552 | 14.6 | 0.90810(16) | 7945.1938(32) | 88 |
| Marion-59 c | EPIC 248557884 | 153.6249 | 4.7552 | 14.6 | 3.06423(39) | 7944.414(3) | 26 |
| Marion-60 b | EPIC 248787343 | 160.6106 | 10.3767 | 15.2 | 2.74532(29) | 7946.7085(23) | 28 |
| Marion-61 b | EPIC 211474513 | 132.8136 | 12.7700 | 16.2 | 4.20921(62) | 8134.0158(36) | 19 |
| Marion-62 b | EPIC 249705557 | 231.1127 | −19.1576 | 14.6 | 2.03959(13) | 8033.8295(15) | 42 |
| Marion-63 b | EPIC 248794162 | 161.4871 | 10.5425 | 15.8 | 0.590961(39) | 7945.3741(15) | 128 |
| Marion-64 b | EPIC 246402240 | 348.9088 | −0.9268 | 15.1 | 3.04053(28) | 7775.2617(23) | 24 |
| Marion-64 c | EPIC 246402240 | 348.9088 | −0.9268 | 15.1 | 5.91504(65) | 7776.9344(26) | 12 |
| Marion-65 b | EPIC 220556827 | 13.8305 | 8.0569 | 15.4 | 3.05835(38) | 7431.4428(29) | 25 |
| Marion-66 b | EPIC 248663062 | 156.7273 | 7.4430 | 12.5 | 3.84794(45) | 7945.8768(36) | 21 |
| Marion-67 b | EPIC 203975038 | 253.5650 | −24.1772 | 13.8 | 0.9833390(77) | 6969.2842(43) | 150 |
| Marion-68 b | EPIC 248592406 | 162.4300 | 5.6775 | 15.6 | 5.3551(19) | 7943.1151(58) | 14 |
| Marion-68 c | EPIC 248592406 | 162.4300 | 5.6775 | 15.6 | 15.3401(63) | 7941.4435(86) | 5 |
| Marion-69 b | EPIC 246511344 | 350.3437 | 2.4376 | 14.0 | 3.76127(54) | 7778.1375(44) | 20 |
| Marion-69 c | EPIC 246511344 | 350.3437 | 2.4376 | 14.0 | 9.4010(36) | 7776.8409(73) | 8 |
| Marion-70 b | EPIC 201304636 | 174.3292 | −2.3818 | 15.0 | 7.4051(16) | 6853.0546(63) | 11 |
| Marion-71 b | EPIC 212401545 | 204.8632 | −14.8794 | 14.2 | 6.03577(77) | 7255.6121(26) | 13 |
| Marion-72 b | EPIC 211797214 | 136.4634 | 17.2765 | 15.7 | 4.10839(67) | 8135.542(4) | 19 |
| Marion-73 b | EPIC 228965971 | 189.3511 | −2.1061 | 15.4 | 6.1552(28) | 7627.136(9) | 8 |
| Marion-74 b | EPIC 247444723 | 72.3998 | 21.7607 | 13.5 | 5.8483(10) | 7860.9589(34) | 13 |
| Marion-76 b | EPIC 251384468 | 137.1216 | 23.7726 | 14.7 | 4.25413(79) | 8134.5642(41) | 19 |
| Marion-77 b | EPIC 246436375 | 347.4597 | 0.1473 | 15.4 | 2.34262(43) | 7776.5962(43) | 30 |

**Table 6. Stars and planets.** Star radii and masses are in units of the Sun, planet radii in units of Earth, and light in units of what Earth gets from the Sun. The errors of planet radii include 4% for the star. Marion-7 c, 62 b and 71 b may only graze their stars. By the middle values of the fits, only Marion-7 c does. The radii of all three are middle values with wide errors, and the planets could be much larger. Two more radii are not safe: Marion-10 c would have 0.65 with the depth in the EVEREST light, and Marion-37 b would have 1.74 to 1.82 if its star is as young as its group. The depth is the square of the radius ratio for K2 stars and the measured depth of the dip for TESS stars. The radii of Marion-18 b and 39 b are 5% to 6% larger than their depths give, because they allow for the light of a companion star. For Marion-1 the depths are the range that the second analysis gave with different methods (Section 7). Where a planet of a K2 star crosses near the edge of the star, the dip itself is shallower than the depth given here: averaged over the transit, K2 saw 0.03% for Marion-62 b and 71 b.

| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (%) | Length (h) | Planet radius | Light | Evidence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-1 b | 17.9 | 0.26 | 0.24 | 3,270 | 0.28–0.34 | 1.3 | 1.56 +0.12 −0.11 | 5.9 | strong |
| Marion-1 c | 17.9 | 0.26 | 0.24 | 3,270 | 0.32–0.45 | 1.4 | 1.75 +0.16 −0.18 | 4.0 | strong |
| Marion-2 b | 125 | 0.24 | 0.21 | 3,290 | 0.16 | 0.9 | 1.05 +0.27 −0.15 | 12 | thin |
| Marion-2 c | 125 | 0.24 | 0.21 | 3,290 | 0.35 | 1.2 | 1.56 +0.14 −0.15 | 4.5 | strong |
| Marion-2 d | 125 | 0.24 | 0.21 | 3,290 | 0.31 | 1.8 | 1.46 +0.12 −0.12 | 1.37 | fair |
| Marion-3 b | 67.9 | 0.22 | 0.18 | 3,220 | 0.48 | 1.3 | 1.64 +0.18 −0.14 | 0.77 | strong |
| Marion-4 b | 79.4 | 0.34 | 0.32 | 3,550 | 0.12 | 1.5 | 1.29 +0.19 −0.14 | 1.16 | strong |
| Marion-5 b | 47.2 | 0.23 | 0.20 | 3,210 | 0.27 | 1.2 | 1.31 +0.10 −0.09 | 4.3 | strong |
| Marion-6 b | 42.7 | 0.32 | 0.30 | 3,480 | 0.18 | 1.9 | 1.39 +0.11 −0.11 | 2.8 | strong |
| Marion-6 c | 42.7 | 0.32 | 0.30 | 3,480 | 0.20 | 2.0 | 1.47 +0.21 −0.18 | 1.04 | thin |
| Marion-7 b | 24.6 | 0.20 | 0.17 | 3,110 | 0.21 | 0.7 | 1.04 +0.08 −0.08 | 16 | strong |
| Marion-7 c | 24.6 | 0.20 | 0.17 | 3,110 | 0.35 | 0.6 | 2.07 +2.25 −0.60 | 3.4 | fair |
| Marion-8 b | 26.7 | 0.29 | 0.27 | 3,300 | 0.15 | 1.1 | 1.26 +0.09 −0.08 | 15 | strong |
| Marion-9 b | 42.8 | 0.26 | 0.23 | 3,150 | 0.23 | 1.0 | 1.40 +0.10 −0.09 | 16 | strong |
| Marion-9 c | 42.8 | 0.26 | 0.23 | 3,150 | 0.26 | 1.1 | 1.42 +0.14 −0.13 | 6.3 | fair |
| Marion-10 c | 83.9 | 0.34 | 0.33 | 3,700 | 0.08 | 2.3 | 1.09 +0.09 −0.09 | 1.72 | thin |
| Marion-12 b | 64.5 | 0.39 | 0.38 | 3,570 | 0.11 | 0.8 | 1.40 +0.14 −0.12 | 200 | fair |
| Marion-12 c | 64.5 | 0.39 | 0.38 | 3,570 | 0.24 | 1.3 | 2.17 +0.21 −0.21 | 13 | strong |
| Marion-13 b | 110 | 0.37 | 0.36 | 3,490 | 0.13 | 0.7 | 1.49 +0.11 −0.10 | 247 | strong |
| Marion-14 b | 45.2 | 0.20 | 0.17 | 3,110 | 0.34 | 1.0 | 1.32 +0.12 −0.11 | 5.3 | strong |
| Marion-15 b | 56.6 | 0.31 | 0.29 | 3,450 | 0.12 | 1.0 | 1.23 +0.10 −0.10 | 20 | strong |
| Marion-16 b | 24.6 | 0.18 | 0.15 | 2,980 | 0.21 | 0.7 | 0.97 +0.13 −0.11 | 13 | strong |
| Marion-17 b | 88.6 | 0.29 | 0.27 | 3,410 | 0.08 | 1.2 | 0.91 +0.08 −0.08 | 12 | strong |
| Marion-18 b | 59.4 | 0.25 | 0.22 | 3,300 | 0.16 | 1.6 | 1.17 +0.10 −0.09 | 2.3 | thin |
| Marion-19 b | 92.1 | 0.39 | 0.38 | 3,420 | 0.12 | 0.7 | 1.62 +0.18 −0.17 | 163 | strong |
| Marion-20 b | 77.0 | 0.38 | 0.36 | 3,490 | 0.11 | 0.7 | 1.34 +0.11 −0.09 | 250 | strong |
| Marion-21 b | 46.9 | 0.25 | 0.23 | 3,380 | 0.19 | 1.1 | 1.17 +0.10 −0.09 | 14 | strong |
| Marion-22 b | 91.5 | 0.24 | 0.21 | 3,380 | 0.29 | 1.2 | 1.40 +0.16 −0.15 | 5.1 | fair |
| Marion-23 b | 74.6 | 0.31 | 0.28 | 3,310 | 0.26 | 1.0 | 1.71 +0.14 −0.14 | 31 | fair |
| Marion-24 b | 119 | 0.32 | 0.30 | 3,470 | 0.19 | 1.9 | 1.54 +0.15 −0.13 | 2.5 | strong |
| Marion-25 b | 58.8 | 0.37 | 0.36 | 3,410 | 0.14 | 1.0 | 1.64 +0.17 −0.17 | 6.9 | strong |
| Marion-26 b | 177 | 0.27 | 0.24 | 3,400 | 0.21 | 0.7 | 1.33 +0.28 −0.17 | 51 | strong |
| Marion-27 b | 39.2 | 0.38 | 0.37 | 3,490 | 0.10 | 1.2 | 1.24 +0.11 −0.11 | 32 | strong |
| Marion-28 b | 70.6 | 0.20 | 0.17 | 3,130 | 0.51 | 1.0 | 1.48 +0.13 −0.13 | 4.0 | fair |
| Marion-29 b | 74.3 | 0.33 | 0.31 | 3,550 | 0.25 | 1.4 | 1.79 +0.13 −0.13 | 14 | fair |
| Marion-30 b | 31.9 | 0.14 | 0.11 | 2,900 | 0.59 | 0.6 | 1.16 +0.12 −0.11 | 3.3 | fair |
| Marion-31 b | 30.2 | 0.21 | 0.18 | 3,210 | 0.25 | 1.0 | 1.11 +0.10 −0.10 | 9.1 | fair |
| Marion-32 b | 86.9 | 0.38 | 0.37 | 3,440 | 0.20 | 1.7 | 1.65 +0.18 −0.15 | 6.4 | fair |
| Marion-33 b | 74.6 | 0.20 | 0.17 | 3,030 | 0.40 | 0.5 | 1.46 +0.10 −0.09 | 73 | fair |
| Marion-34 b | 51.7 | 0.31 | 0.29 | 3,440 | 0.17 | 1.4 | 1.36 +0.12 −0.11 | 11 | fair |
| Marion-35 b | 35.6 | 0.18 | 0.15 | 3,070 | 0.43 | 0.8 | 1.23 +0.11 −0.11 | 9.0 | fair |
| Marion-36 b | 99.3 | 0.36 | 0.35 | 3,400 | 0.08 | 1.2 | 1.14 +0.11 −0.10 | 33 | fair |
| Marion-37 b | 46.0 | 0.30 | 0.28 | 3,090 | 0.25 | 1.6 | 1.58 +0.15 −0.15 | 4.1 | fair |
| Marion-38 b | 49.4 | 0.17 | 0.14 | 3,100 | 0.40 | 0.9 | 1.16 +0.12 −0.11 | 3.7 | thin |
| Marion-39 b | 96.4 | 0.44 | 0.43 | 3,420 | 0.06 | 1.3 | 1.18 +0.21 −0.18 | 11 | fair |
| Marion-40 b | 80.7 | 0.18 | 0.15 | 3,110 | 0.34 | 1.1 | 1.13 +0.13 −0.10 | 2.1 | fair |
| Marion-41 b | 101 | 0.22 | 0.19 | 3,220 | 0.40 | 0.9 | 1.47 +0.14 −0.12 | 13 | thin |
| Marion-42 b | 54.3 | 0.39 | 0.38 | 3,420 | 0.09 | 0.7 | 1.26 +0.13 −0.13 | 249 | thin |
| Marion-43 b | 60.1 | 0.35 | 0.34 | 3,430 | 0.20 | 1.9 | 1.61 +0.15 −0.15 | 4.2 | thin |
| Marion-44 b | 49.6 | 0.28 | 0.25 | 3,310 | 0.31 | 2.3 | 1.60 +0.15 −0.15 | 0.87 | thin |
| Marion-45 b | 43.3 | 0.39 | 0.38 | 3,350 | 0.20 | 2.1 | 1.84 +0.14 −0.14 | 4.1 | thin |
| Marion-46 b | 159 | 0.40 | 0.39 | 3,500 | 0.08 | 2.2 | 1.22 +0.09 −0.10 | 4.3 | thin |
| Marion-47 b | 57.8 | 0.31 | 0.29 | 3,400 | 0.14 | 0.7 | 1.17 +0.13 −0.12 | 97 | thin |
| Marion-48 b | 65.2 | 0.27 | 0.24 | 3,360 | 0.17 | 1.2 | 1.20 +0.15 −0.14 | 13 | thin |
| Marion-49 b | 152 | 0.30 | 0.27 | 3,500 | 0.23 | 1.0 | 1.54 +0.31 −0.26 | 9.2 | thin |
| Marion-51 b | 117 | 0.36 | 0.35 | 3,370 | 0.14 | 0.7 | 1.61 +0.14 −0.13 | 245 | strong |
| Marion-53 b | 248 | 0.54 | 0.53 | 3,820 | 0.09 | 1.6 | 1.77 +0.14 −0.14 | 59 | strong |
| Marion-54 b | 186 | 0.61 | 0.60 | 4,030 | 0.05 | 2.4 | 1.55 +0.10 −0.11 | 13 | strong |
| Marion-55 b | 197 | 0.62 | 0.61 | 4,110 | 0.03 | 2.1 | 1.26 +0.14 −0.13 | 36 | strong |
| Marion-56 b | 139 | 0.30 | 0.28 | 3,320 | 0.23 | 0.5 | 1.72 +0.16 −0.16 | 209 | fair |
| Marion-57 b | 117 | 0.50 | 0.50 | 3,920 | 0.08 | 2.2 | 1.57 +0.16 −0.16 | 4.3 | fair |
| Marion-58 b | 73.8 | 0.52 | 0.51 | 3,540 | 0.09 | 0.9 | 1.65 +0.27 −0.29 | 71 | fair |
| Marion-59 b | 126 | 0.47 | 0.46 | 3,580 | 0.03 | 1.0 | 0.92 +0.13 −0.11 | 160 | thin |
| Marion-59 c | 126 | 0.47 | 0.46 | 3,580 | 0.07 | 1.5 | 1.36 +0.13 −0.12 | 32 | fair |
| Marion-60 b | 190 | 0.53 | 0.53 | 3,750 | 0.06 | 1.6 | 1.45 +0.14 −0.12 | 52 | fair |
| Marion-61 b | 228 | 0.52 | 0.52 | 3,740 | 0.09 | 1.9 | 1.70 +0.15 −0.14 | 28 | fair |
| Marion-62 b | 102 | 0.46 | 0.46 | 3,540 | 0.08 | 0.6 | 1.47 +1.16 −0.37 | 51 | fair |
| Marion-63 b | 273 | 0.50 | 0.50 | 3,790 | 0.11 | 0.6 | 1.82 +0.49 −0.34 | 392 | thin |
| Marion-64 b | 171 | 0.49 | 0.49 | 3,690 | 0.07 | 1.3 | 1.45 +0.15 −0.15 | 38 | thin |
| Marion-64 c | 171 | 0.49 | 0.49 | 3,690 | 0.12 | 1.9 | 1.87 +0.17 −0.16 | 16 | thin |
| Marion-65 b | 251 | 0.60 | 0.59 | 3,780 | 0.07 | 1.8 | 1.73 +0.17 −0.16 | 56 | thin |
| Marion-66 b | 75.9 | 0.55 | 0.54 | 3,990 | 0.01 | 1.9 | 0.72 +0.05 −0.05 | 44 | thin |
| Marion-67 b | 107 | 0.50 | 0.50 | 3,730 | 0.03 | 1.1 | 0.89 +0.12 −0.09 | 188 | thin |
| Marion-68 b | 230 | 0.53 | 0.53 | 3,760 | 0.06 | 1.8 | 1.44 +0.30 −0.19 | 22 | thin |
| Marion-68 c | 230 | 0.53 | 0.53 | 3,760 | 0.08 | 2.5 | 1.60 +0.25 −0.22 | 5.3 | thin |
| Marion-69 b | 78.8 | 0.46 | 0.46 | 3,580 | 0.05 | 1.7 | 1.14 +0.08 −0.08 | 24 | thin |
| Marion-69 c | 78.8 | 0.46 | 0.46 | 3,580 | 0.05 | 2.0 | 1.16 +0.27 −0.18 | 7.0 | thin |
| Marion-70 b | 184 | 0.54 | 0.53 | 3,900 | 0.05 | 2.1 | 1.27 +0.15 −0.14 | 17 | thin |
| Marion-71 b | 115 | 0.54 | 0.54 | 3,710 | 0.09 | 1.0 | 1.74 +1.79 −0.43 | 18 | thin |
| Marion-72 b | 279 | 0.57 | 0.56 | 3,860 | 0.06 | 1.9 | 1.48 +0.18 −0.15 | 38 | thin |
| Marion-73 b | 298 | 0.62 | 0.60 | 4,230 | 0.06 | 2.4 | 1.59 +0.15 −0.15 | 36 | thin |
| Marion-74 b | 62.7 | 0.57 | 0.56 | 3,500 | 0.08 | 2.2 | 1.76 +0.15 −0.14 | 16 | thin |
| Marion-76 b | 170 | 0.58 | 0.57 | 3,770 | 0.06 | 1.9 | 1.51 +0.17 −0.15 | 34 | thin |
| Marion-77 b | 252 | 0.56 | 0.55 | 3,800 | 0.08 | 1.6 | 1.70 +0.18 −0.15 | 72 | thin |

![Folded transits of Marion-1 to Marion-49](../../figures/paper_1_figure_1a_transits_marion_1_to_49.png){width=6.6in}

![Folded transits of Marion-50 to Marion-77](../../figures/paper_1_figure_1b_transits_marion_50_to_77.png){width=6.6in}

**Figure 1.** Light of each star around the predicted transit, with all transits folded together. Each panel gives the name without “Marion-” and the period in days. Points are averages with their uncertainty. The red line is the fitted transit. Time is in units of the transit length and light in units of the fitted depth, so that all candidates can be compared.

![Planet radius against light received](../../figures/paper_1_figure_2_radius_and_light.png){width=6.6in}

**Figure 2.** Planet radius against the light a planet gets. Blue circles are the main list and brown squares the larger candidates. The dashed line marks 1.6 Earth radii. Green shows the habitable zone of a star of 3,300 K ([Kopparapu et al. 2014](https://arxiv.org/abs/1404.5292)). Arrows mark transits that may only graze the star. Their planets could be larger.

**Sizes of the K2 candidates.** The depths in Table 6 come from our own light curves of the raw pixels. In the published EVEREST light the dips of the 72 K2 candidates of this paper are 10% shallower in the median, which would make the planets 5% smaller. Part of the gap may come from EVEREST, which can eat into faint dips and does not take off the light of neighbor stars. Part of it may be luck, because a signal also had to pass a limit in our own light. The gap is widest for Marion-10 c. Its dip is 0.03% deep in EVEREST and 0.08% in our light, and with the EVEREST depth it would have 0.65 Earth radii.

**Notes on individual stars.**

- **Marion-1** is the nearest system and has a section of its own (Section 7).
- **Marion-2** has three candidates, at 2.72, 5.66 and 13.8 days.
- **Marion-4** has a second candidate, with a year of 75.7 days. The fourth paper of this survey (Peyton 2026d) reports it as Marion-4 c. The volunteer Dolorous_Edd had noted one of its dips in 2016.
- **Marion-5** belongs to the Hyades, the nearest open star cluster, which is about 750 million years old ([Gagné et al. 2018](https://arxiv.org/abs/1801.09051)). TESS watched the star in 2021 and 2023 and shows a dip of the same depth at the predicted times, but only at 2.9σ.
- **Marion-7 and Marion-16** lie 24.6 parsecs away and Marion-8 26.7 parsecs. They are the nearest systems after Marion-1. Marion-7 b and Marion-16 b are about as wide as Earth. The transit of Marion-7 c probably only grazes the star, so its size is very uncertain. Marion-16 is a likely member of the young Carina-Near group ([Gagné & Faherty 2018](https://arxiv.org/abs/1805.11715)), which is about 200 million years old (Gagné et al. 2018).
- **Marion-9** has a faint star 2.4 arcseconds away, which TESS cannot separate from it. That star would have to lose 7% to 15% of its light to make the dips, depending on its color. Gaia measured it 71 times. None of these moments falls into a dip of b, and two fall into dips of c. Single measurements scatter by 1.8%. One of the two shows normal light, which speaks against the faint star. The other shows 5.6% less, about 3σ, close to what the dips need. So the question is open for both b and c.
- **Marion-12, Marion-39, Marion-58 and Marion-74** are close pairs of stars. We do not know which star of the pair the planet circles. Only for Marion-12 is there a hint: Gaia measured both stars during two dips of c. The brighter star was 0.41 ± 0.15% fainter than usual, and we expect 0.34%. The other star would have had to lose 1.1% to make the dip, and it lost nothing (−0.07 ± 0.40%). So c most likely circles the brighter one. The radii in Table 6 treat each pair as one star that gives all the light. If the two stars of a pair are alike, each is smaller than that, but the light of the other weakens the dip. Together this makes the planets of Marion-12, 58 and 74 larger by 7%, 10% and 11%. Marion-74 b would then have 1.95 Earth radii, more than our main list allows. The radius of Marion-39 b already allows for the second star, by 5%. The same sum would give 8%, or 1.22 Earth radii. If a planet circles the fainter star of a pair, it is larger still.
- **Marion-18** is a pair 0.28 arcseconds apart, and one of the two seems to be a pair itself. [LAMOST](https://www.lamost.org/dr12/) took three good spectra. They give speeds of −36, −8 and −50 km/s along our line of sight, in March 2016, November 2017 and December 2019, each good to about 5 km/s. The known companion is much too far away to do that. So a third star is probably close to one of the two. Such a close pair can make dips like these, and it could explain why TESS sees them almost six times as deep as K2 does. But the speeds do not follow the 9.83 days of the signal, so the link is not shown. Marion-18 b keeps its place because its number is in use, but it is the first candidate that we would drop.
- **Marion-20 b** has a period close to twice the 6-hour rhythm of the thrusters of K2. TESS sees the same dips years later at 5.2σ, and none of 3,000 wrong periods did as well.
- **Marion-22.** ExoFOP has sharp images of this star, taken with Gemini South in January 2025 by the program of Joel Hartman, but no planet and no candidate. Astronomers seldom do that without a reason, so somebody may have seen the dips before us. That is why Marion-22 b does not count as new.
- **Marion-27 b** stands on two lists of others, one of raw signals and one of signals set aside (Section 4).
- **Marion-37** is a member of the Tucana-Horologium group ([Kraus et al. 2014](https://arxiv.org/abs/1403.0050); [Hunt & Reffert 2023](https://arxiv.org/abs/2303.13424)), which is about 45 million years old (Gagné et al. 2018). If the planet is real, it is one of the youngest small ones known. A star that young is wider than we assume, by 10% to 15% as we estimate, and so is its planet. That would make it 1.74 to 1.82 Earth radii wide instead of 1.58, above the limit of 1.6. The star turns once in 0.88 days, and the period of the dips is 6.96 turns. That is close to seven. Still, the difference adds up to a whole turn after about 25 transits, and TESS saw the dips from 2019 to 2026 on one clock, so the spin does not make them. But Kraus et al. measured that the edge of the star moves at only 10.8 km/s along our line of sight, where its width and its spin give 17 to 20 km/s. So we seem to look at the star from 30 to 40 degrees off its pole, and a planet that crosses it would be on a strongly tilted orbit. That is one more reason for doubt.
- **Marion-44** has a companion 7.5 arcseconds away. The pair has been known as LDS 2057 since 1965 ([Washington Double Star Catalog](https://doi.org/10.1086/323920)), and Gaia gives both stars the same distance and the same motion. The companion gives about an eighth as much light. The pixel test of Section 8 prefers the brighter star, at 2.8σ. If the planet circles the companion, it is about 2.4 Earth radii wide and gets about a fifth of Earth’s light.
- **Marion-45** is a likely member of the AB Doradus group (Gagné & Faherty 2018), which is about 150 million years old (Gagné et al. 2018), and it turns once in 1.15 days. NASA's light of 2018 and 2020 was part of our search. It shows a dip at each of the five predicted times. Four of them are 0.18% to 0.29% deep, close to our mean of 0.20%, and the fifth falls where the light is messy. NASA's own search noted another signal in the light of 2018, at 9.762 days, which the program ExoMiner++ judges to be no planet ([Valizadegan et al. 2025](https://arxiv.org/abs/2502.09790)). Its period is close to ours, but its dips would come 2.9 days before ours.
- **Marion-48 b** reaches only 4.8σ in our own measurement of the raw images.
- **Marion-67 b** has a period of 23.6 hours, four turns of the 5.9-hour rhythm in which K2 fired its thrusters. The dips are as deep far from the firings as near them, so the thrusters do not explain it. But the signal is weak: measured against the restless light of its star, it reaches 3.2σ in our own light and 5.9σ in EVEREST. Two faint stars 5 arcseconds away could also be the source. Each would have to lose about 5% of its light.
- **Marion-74** is also listed among the outer members of the Hyades, with a probability of 48% (Hunt & Reffert 2023).
- **Marion-64, Marion-70 and Marion-71** may be pairs too. Gaia sees the first and the last wobble, and Marion-70 has a fainter star 1.2 arcseconds away.
- **Marion-66 b** is the smallest candidate, at 0.72 Earth radii. Its star is bright for this survey, at magnitude 12.5. A distant star 5.7 arcseconds away gives a quarter as much light. It would only have to dim by 0.05% to make the dips, and neither the raw pixels nor Gaia can tell which of the two it is.
- **Other cautions.** Marion-29 and Marion-42 lie in crowded fields of stars, and TESS sees dips at the times of Marion-29 b that are more than three times too deep, though with a large error. The odd and even dips of Marion-41 b differ a little, and in the pixel test of Section 8 they are only 0.64 ± 0.11 times as deep. The odd dips of Marion-56 b look deeper than the even ones, at 1.7σ in the light of our search and at 3.5σ in the pixel test. If that is real, two stars eclipse each other every 0.80 days, and there is no planet. The odd and even dips of Marion-43 b differ by 4.1σ in the pixel test, but in the light of our search they are equally deep. The pair Marion-74 gives a second signal at 1.63 days, which Dattilo et al. (2019) list as a pair of eclipsing stars. We do not count it, and it makes Marion-74 b less sure.

**Systems shared with others.** Some of our stars have planets or candidates that others found first, at other periods: Marion-6 at 0.86 days ([Lafarga et al. 2026](https://arxiv.org/abs/2603.22597)), Marion-8 at 5.67 days ([Patel 2026](https://doi.org/10.5281/zenodo.25028289)), Marion-10 at 5.61 days and Marion-76 at 5.42 days ([Dattilo et al. 2019](https://doi.org/10.3847/1538-3881/ab0e12)), Marion-10 also at 8.59 days (Hidalgo Soto 2020), Marion-13 at 6.54 days ([Lastovka et al. 2026](https://arxiv.org/abs/2610.28518)), Marion-30 at 0.50 and 6.70 days ([Claybrook 2026](https://doi.org/10.5281/zenodo.24733521)), Marion-34 at 12.53 days (found by the project [exofinder](https://github.com/colindm/exofinder) of colindm and checked again by [Doos 2026](https://skydex.org/tess-archival-confirmations-2026)), Marion-46 at 5.52 days and Marion-65 at 6.53 days ([Kruse et al. 2019](https://arxiv.org/abs/1907.10806)), Marion-57 at 8.39 days ([Vidar87, September 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/434781?comment=725501); [Aggarwal 2026](https://doi.org/10.5281/zenodo.24440416)), and Marion-72 at 15.57 days (de Leon 2021 in his thesis; Aggarwal 2026). The volunteer Dolorous_Edd had noted one dip of the 5.52-day candidate of Marion-46 [in October 2016](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fb7066d55a0c7bbb000a2b). The volunteer mitch had marked the 6.53-day candidate of Marion-65 [on April 4, 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7659158), and ProtoJeb21 listed it [in May 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=583053).

## 6. Candidates in the habitable zone

Five candidates of the main list get between 77% and 137% of the light that Earth gets (Table 7 and Figure 3). We use the limits of Kopparapu et al. (2014) for the temperature of each star. “Inside” means between their runaway and maximum greenhouse limits. “At the warm edge” means a little closer to the star, but still outside their “recent Venus” limit. That is the light that Venus got about a billion years ago, when its surface was probably dry already. A place in the zone says nothing about air or water.

**Table 7. Candidates in the habitable zone.** Units are as in Table 6.

| Name | Star | Distance (pc) | Period (days) | Planet radius | Light | Place in the zone | Transits | Evidence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-2 d | EPIC 212792259 | 125 | 13.8 | 1.46 +0.12 −0.12 | 1.37 | at the warm edge | 10 | fair |
| Marion-3 b | EPIC 212609826 | 67.9 | 18.0 | 1.64 +0.18 −0.14 | 0.77 | inside | 9 | strong |
| Marion-4 b | EPIC 211904757 | 79.4 | 26.7 | 1.29 +0.19 −0.14 | 1.16 | at the warm edge | 8 | strong |
| Marion-6 c | TIC 118391363 | 42.7 | 25.9 | 1.47 +0.21 −0.18 | 1.04 | at the warm edge | 5 | thin |
| Marion-44 b | TIC 265349929 | 49.6 | 22.4 | 1.60 +0.15 −0.15 | 0.87 | inside | 10 | thin |

![Transits of the five candidates in the habitable zone](../../figures/paper_1_figure_3_habitable_zone.png){width=6.6in}

**Figure 3.** Transits of the five candidates in the habitable zone, folded together.

- **Marion-3 b** is the best of them, with strong evidence. It is inside the zone, near the warm end. Its radius is the open question. At 1.64 Earth radii it may be rock, or it may carry a thick layer of gas. We put the chance that it is below 1.6 at about 40%.
- **Marion-4 b** is closer to Earth in size and also has strong evidence. It gets 16% more light than Earth, so it may have lost its water as Venus did.
- **Marion-2 d** is the outermost of three candidates around one star.
- **Marion-44 b and Marion-6 c** have thin evidence, from ten and five transits. Marion-44 b could also circle the fainter companion of its star. Then it would be larger and just outside the zone, on the cold side (Section 5). The period of Marion-6 c is close to the 26.7 days in which its star turns.

**A second estimate of the light.** The light that a planet gets depends on the radius and temperature that we take for its star. As a test we worked out the light in another way for every star but Marion-1, Marion-12 and Marion-G31, from its brightness in the infrared K band and the table of dwarf stars of [Pecaut & Mamajek (2013)](https://arxiv.org/abs/1307.2657). That gives 7% less light for a typical candidate. The five candidates of Table 7 would get 118% (Marion-2 d), 92% (4 b), 86% (6 c), 80% (44 b) and 67% (3 b) of Earth's light. Marion-4 b and Marion-6 c would then lie inside the zone, and two others would reach its warm edge, Marion-10 c with 116% and Marion-G2 b with 144%. No candidate would leave the zone.

Marion-G1 b, in the list of larger candidates, is inside the zone too, at 78% of Earth’s light. One more signal, on TIC 319259160, would be an Earth-size planet inside the zone with a period of 34.9 days. The second check saw it at only 4σ, so it stays off the list. The second round added no candidate in the zone. Its stars are larger or fainter, and such planets are harder to see around them.

## 7. Marion-1: two candidates that seem to pull on each other

Marion-1 is the red dwarf TIC 42515308, also called GJ 12188. It lies 17.9 parsecs (58 light-years) away in the southern constellation Circinus, and it is about a quarter as wide as the Sun. Two planet candidates cross it, every 4.87 and 6.52 days. TESS watched the star in eight sectors between 2019 and 2026.

**A second analysis.** After the first version of this paper we measured the system again. New code took the light of all eight sectors from the raw images, with a model of every star in the pixels. Both signals and their star hold up. The new shifts of the dips match those of Table 8, with correlations of 0.98 for b and 0.99 for c. This is what changed, and what the first version left out:

- **Sizes.** A bright neighbor, TIC 42515316, shares its TESS pixel. It was 6 arcseconds away in 2019 and 10 in 2026, because Marion-1 moves by 0.54 arcseconds a year. We had not taken off enough of its light. The dips are 0.28% to 0.34% deep for b and 0.32% to 0.45% for c, depending on the method. The radii are 1.56 (+0.12, −0.11) Earth radii for b, where the first version had 1.33, and 1.75 (+0.16, −0.18) for c, where it had 1.56.
- **A pulsating neighbor.** TIC 42515319, a distant star about 20 arcseconds away, pulses with periods near 3.7 and 4.0 hours, and its light leaks into that of Marion-1. The dips show only after about 20 waves are taken out. We had taken them out, but the first version did not say so.
- **Masses.** The new fits give 2.7 and 6.0 Earth masses. We no longer say that both candidates fit solid rock.
- **The forecast.** The range for 2027 is wider than the first version said.

**The dips run early and late.** Table 8 and Figure 4 show how far the dips of each sector fall from a strict clock. Those of Marion-1 b run from 4 minutes early to 29 minutes late, and those of c from 11 minutes early to 8 minutes late. In seven of the eight sectors the two shift in opposite directions, and the correlation is −0.94. When we line the dips up, both signals grow stronger, as they should if the shifts are real.

**Table 8. Shifts of the dips against a strict clock, in minutes.** Plus means late. The values are those of the second check.

| Sector     | 12        | 38       | 65       | 99       | 100      | 101      | 102      | 103      |
|---------|--------|--------|---------|--------|--------|--------|--------|---------|
| Month      | June 2019 | May 2021 | May 2023 | Jan 2026 | Feb 2026 | Mar 2026 | Apr 2026 | May 2026 |
| Marion-1 b | +13 ± 6   | −4 ± 2   | +29 ± 2  | −4 ± 3   | −1 ± 2   | +2 ± 4   | +11 ± 2  | +21 ± 2  |
| Marion-1 c | −3 ± 4    | +1 ± 2   | −11 ± 2  | +6 ± 2   | +8 ± 2   | +5 ± 2   | −2 ± 1   | −7 ± 2   |

![Transits of Marion-1 b and c and their shifts](../../figures/paper_1_figure_4_marion_1.png){width=6.6in}

**Figure 4.** Left and middle: transits of Marion-1 b and c, lined up by the measured shifts. The depths are those of our first analysis, before we took off more of the light of the neighbor star. Right: how late or early the dips of each sector run. Short lines are the orbit model, in which the two planets pull on each other.

Gravity predicts such shifts. The two periods are within 0.44% of a 4:3 rhythm: b circles four times while c circles three times. Planets in such a rhythm always meet at nearly the same place, so their pulls add up, and the dips of the two swing back and forth in opposite senses ([Lithwick et al. 2012](https://arxiv.org/abs/1207.4192)). For these periods one full swing should take 371 days. At the phase that the theory predicts, the dips swing by 22.5 ± 1.7 minutes to either side for b and by 14.7 ± 1.7 minutes for c.

**A blind check.** A separate instance of the AI model measured the dip times again with its own photometry, without knowing our result. It also received two other systems of this paper and two made-up light curves, one with planets that pull on each other and one without. It judged both made-up cases correctly and found the other two systems, Marion-6 and Marion-9, regular. It found Marion-1 irregular. It then planted more than 1,000 sets of strictly regular dips for each planet in the light curve of Marion-1, and in none of them did the dips stray as far as the real ones. The second analysis planted 400 pairs of regular planets. Three fakes of b and 25 of c looked as irregular as the real ones, but none did so in both planets at once.

**Masses.** The size of the swings depends on how heavy the planets are. The first version gave 2.2 (+1.2, −0.9) Earth masses for b and 4.8 (+2.8, −1.2) for c, and a second program 2.3 and 5.8. The orbit fits of the new analysis give 2.7 (2.4 to 3.2) and 6.0 (5.2 to 7.2). These ranges are preliminary, because the fits have not fully settled. At 1.56 and 1.75 Earth radii, solid planets made like Earth would weigh 5.2 and 7.9 Earth masses ([Zeng et al. 2016](https://arxiv.org/abs/1512.08827)). Planet b seems lighter than that, which hints at gas or water. The chance that a planet is narrower than 1.6 Earth radii is about 60% for b and 20% for c. So we no longer say that both fit solid rock.

**How sure this is.** A strict clock fits the 16 shifts of Table 8 badly (χ² = 318). The orbit model fits them all (χ² = 9.2), though it has ten free numbers. Opposite shifts of this kind have confirmed planets in the Kepler field ([Fabrycky et al. 2012](https://arxiv.org/abs/1201.5415)), because two planets can only pull on each other if they circle the same star. We still call the two candidates, for four reasons. TESS caught only parts of the swing. A simple wave of the predicted 371 days does not describe the shifts well (χ² = 60), and waves of 218 to 834 days do almost as well as the best one, at 295 days. The orbit model misses the dips of b in sector 38 by about 16 minutes when it is fitted without that sector. And a third planet could be there and would change the masses.

**A test in 2027.** New dips would tell more. In January 2027 the orbit model and a strict clock still agree within their errors (Table 9). In mid-July 2027, when the star stands high in the evening sky of the south, the new fits put b most likely 53 minutes late and c 26 minutes early, counted from the strict clock of Table 5. The 95% ranges run from 2 minutes early to 65 minutes late for b, and from 37 minutes early to 5 minutes late for c. The first version gave 53 to 86 and 21 to 38 minutes, which was too narrow. A few transits in 2027 would help a lot, but one good night may not settle it. Velocities would weigh the planets directly.

## 8. Discussion

These are planet candidates, not confirmed planets.

**What could still be wrong.**

- **Noise.** With this many stars, noise alone makes some convincing signals. By the tests of Section 3 it would give about 6 signals above our main limit in the TESS light. In the K2 data, light turned upside down gave about 20 signals above S = 7.5. Shuffled light gave 39 above S = 7.5 for the smaller red dwarfs and 17 above S = 7 for the larger ones. These counts come after the automatic cuts and before any vetting by hand. The K2 list goes deeper than S = 7.5. Above S = 7, light turned upside down gave 63 signals of red dwarfs (Peyton 2026c). Vetting should remove most of them, and the second check let none of the 32 planted false signals through. How many are left we can judge but not calculate. Our guess is about one in ten, or 10 to 20 of all 126, mostly among the thin ones. Seven of the thin K2 finds have search scores between 6.5 and 7.0, weaker than anything the noise tests count. By the odds of Section 4, pairs of eclipsing stars would add about two.
- **A higher limit (note added with Data Release 3).** The third paper of this survey (Peyton 2026c) measured 78 signals that must be noise, because the search had found them in light turned upside down. In our own measurement of the raw K2 pixels, 13 of the 63 from red dwarfs reached 5σ, which had been enough for this paper. Only two reached 6.2σ, which we ask for now. Eleven K2 candidates of this paper lie between the two: Marion-46 b, 49 b, 59 b, 67 b, 68 c, 69 c, 73 b, 76 b, G29 c, G33 b and G41 b. All are graded thin. Each of them passed the second check, so they stay on the lists, but doubt them first. This is not quite even-handed: the third paper found three signals between 5σ and 6.2σ that had passed the second check too, and it did not list them.
- **Shared light.** The checks used different software on the same recorded light, so they are not fully independent. A second telescope is. TESS shows dips of about the right depth at the predicted times of four K2 candidates: Marion-20 b (5.2σ), Marion-G10 b (4.2σ), Marion-5 b (2.9σ) and Marion-G4 b (2.6σ). The last two are only hints. For three more it shows dips that come at the right times but are three to six times too deep: Marion-18 b (5.5σ), Marion-G12 b (3.9σ) and Marion-29 b (3.2σ). The excess is clear only for Marion-18 b. Another star may be involved there. Three others, Marion-39 b, Marion-G8 b and Marion-G11 b, reach 3.0 to 3.2σ, but there 5% to 8% of wrong periods do as well.
- **Hidden stars.** A faint pair of eclipsing stars within about an arcsecond of a target could imitate a planet, and none of our data can exclude that. A single faint companion would make the planet larger than we say. By the odds of Section 4, about a dozen of all 126 planets should circle such a companion. Nine stars of the main list are known or suspected pairs (Section 5). For Marion-22, 57 and G38 the ExoFOP site lists sharp images from the Gemini telescopes, and no companion. For seven candidates of this paper another star further out could be the source: Marion-9 b and c, 44 b, 66 b and 67 b (Section 5), Marion-34 b (below) and Marion-G37 b (in the list of larger candidates).
- **Light of neighbors.** A TESS pixel holds the light of many stars, and the size of a planet depends on how much of it we take off. For Marion-1 we had taken off too little. So we measured all other TESS candidates of the survey again, 53 in all, 51 of this paper and two of the second, straight from the pixels. We took the sky off every image, left out dips within a day of a gap in the light, and fitted the lost light with the image of a star. Nineteen stars without close neighbors set the scale. On average the new depths are 1.02 ± 0.02 times the depths in the light of our search. For the ten stars with the brightest neighbors in the same pixels, Marion-9, 12, 33, 34, 35, 42, 51, G9, G13 and G20, the factor is 1.02 ± 0.03. So the light of neighbors has not made our candidates look too small or too large as a group, and we leave the sizes as they are. Single depths scatter by a third more than their errors say, and a typical radius would change by 6%. The widest gaps are those of Marion-41 b (0.64 ± 0.11) and Marion-8 b (1.45 ± 0.15). By their new depths, three candidates would be too large for the main list, which ends at 1.85 Earth radii: Marion-25 b with 1.97 (factor 1.44 ± 0.18), Marion-19 b with 1.90 (1.38 ± 0.15) and Marion-43 b with 1.87 (1.34 ± 0.15). But in a wider circle of pixels their factors are only 1.09, 1.26 and 1.15, and all three stay below the limit. In that circle a fourth, Marion-32 b, would exceed it, with 1.87 (1.29 ± 0.14), but in the smaller one it has 1.75. So we leave all four where they are. For Marion-37 b and 45 b the test fails, because the light of these young stars is too restless. The table `pixel_test_tess.csv` of Data Release 1 has all values.
- **Which star dims.** The same test shows where the lost light comes from. For 39 of the 53 candidates it excludes every other star that Gaia lists, at 3.4σ or more. For Marion-44 b the companion is only 2.8σ behind, so it stays possible (Section 5). For the other 13 we looked at Gaia’s own measurements, which tell the stars apart. They clear Marion-27 b, 42 b and G13 b, although the pixels alone lean a little to the neighbor for 27 b and G13 b. They make a neighbor unlikely for Marion-12 b, 12 c and G34 b. Marion-9 b and c stay open (Section 5). Marion-34 b has two faint stars nearby that would have to lose 76% and 18% of their light, and Marion-32 b has one that would have to lose 65%, which is hardly possible. The dips of Marion-6 c, 45 b and 48 b are too weak for this test.
- **Size is not mass.** We estimate how wide these planets are, not what they are made of. Marion-1 is the only system with estimated masses.
- **Earlier claims.** Many private searches are posted online every week, and some pages could not be read. Others were first with nine of our candidates, one more is open (Section 4), and there may be more.

**What would settle it.**

- **Marion-1** should come first. Its transits are about 0.3% and 0.4% deep, so a telescope of about one meter in the southern hemisphere could time them on good nights. Velocities could weigh both planets.
- **Marion-3 b and Marion-4 b** can be watched from both hemispheres. The transit of Marion-3 b is deep enough for a telescope of one to two meters. That of Marion-4 b, at 0.12%, may need a space telescope.
- **Deep transits are the easiest to confirm.** Marion-G18 b blocks 2.0% of the light of its star and Marion-G14 b 1.0%. A telescope of one meter or a little less can see that.
- **Sharp images** from a large telescope would show companions of the K2 stars.

**Table 9. Next transits.** Times are at Earth in UTC, for January 2027 or later. The times of Marion-1 and their uncertainties come from the orbit model of the first version, whose ranges for 2027 were too narrow (Section 7). Depths are defined as in Table 6.

| Name | Mid-transit, first three from January 1 (UTC) | Uncertainty (min) | Depth (%) | Length (h) | Mag | Dec (°) |
| --- | --- | --- | --- | --- | --- | --- |
| Marion-1 b | Jan 3, 20:08; Jan 8, 17:02; Jan 13, 13:48 | 20 | 0.28–0.34 | 1.3 | 11.2 | −58 |
| Marion-1 c | Jan 2, 12:24; Jan 9, 00:51; Jan 15, 13:21 | 10 | 0.32–0.45 | 1.4 | 11.2 | −58 |
| Marion-3 b | Jan 15, 12:12; Feb 2, 10:59; Feb 20, 09:46 | 24 | 0.48 | 1.3 | 15.0 | −10 |
| Marion-4 b | Jan 3, 10:11; Jan 30, 02:17; Feb 25, 18:25 | 25 | 0.12 | 1.5 | 14.1 | 19 |
| Marion-5 b | Jan 2, 07:33; Jan 7, 13:45; Jan 12, 19:56 | 20 | 0.27 | 1.2 | 14.4 | 19 |
| Marion-7 b | Jan 1, 13:21; Jan 3, 03:26; Jan 4, 17:31 | 2 | 0.21 | 0.7 | 12.7 | −8 |
| Marion-8 b | Jan 1, 22:50; Jan 4, 16:21; Jan 7, 09:51 | 2 | 0.15 | 1.1 | 11.7 | −17 |
| Marion-9 b | Jan 1, 09:42; Jan 3, 10:26; Jan 5, 11:10 | 5 | 0.23 | 1.0 | 13.3 | −49 |
| Marion-14 b | Jan 2, 22:32; Jan 6, 12:51; Jan 10, 03:09 | 4 | 0.34 | 1.0 | 13.9 | −63 |
| Marion-16 b | Jan 1, 18:03; Jan 3, 06:09; Jan 4, 18:16 | 7 | 0.21 | 0.7 | 13.1 | −88 |
| Marion-G9 b | Jan 2, 11:18; Jan 10, 23:40; Jan 19, 12:02 | 6 | 0.30 | 1.4 | 12.4 | 54 |
| Marion-G14 b | Jan 1, 23:56; Jan 4, 04:47; Jan 6, 09:38 | 4 | 0.97 | 1.0 | 14.5 | −43 |
| Marion-G18 b | Jan 1, 01:13; Jan 3, 11:52; Jan 5, 22:31 | 3 | 2.00 | 0.7 | 15.1 | 48 |
| Marion-G19 b | Jan 5, 22:30; Jan 11, 22:40; Jan 17, 22:49 | 10 | 0.64 | 1.6 | 14.8 | 78 |
| Marion-G22 b | Jan 1, 07:22; Jan 7, 06:05; Jan 13, 04:48 | 9 | 0.65 | 1.5 | 14.1 | 66 |

**Relation to other searches.** Many groups searched the TESS light of red dwarfs in 2026. [Kriebel (2026)](https://doi.org/10.5281/zenodo.25468603) searched 29,858 stars of magnitude 13.5 to 15.5 within 100 parsecs at periods up to 15 days. [Robling (2026)](https://jackrobling.github.io/planet-hunting) searched 19,401 stars within 100 parsecs up to 25 days. Claybrook (2026) searched 231,985 K and M dwarfs within 200 parsecs and called 136 signals new. [Kapoor (2026)](https://github.com/RajveerKapoor/space) looked for planets in the habitable zones of 73,546 cool dwarfs. [Faschian (2026)](https://arxiv.org/abs/2612.26493) searched 55,080 red dwarfs with at least five sectors of data. Our search differs in three ways. Where NASA has published no light curve it measures its own from the images. It joins all sectors of all years in step, also for faint stars out to 150 parsecs. And it covers K2 and Kepler with the same tests.

About 30 published searches list planets or candidates from the K2 light. That many new signals were still there surprised us. Two things may explain it. We took only stars that Gaia shows to be red dwarfs, so that a shallow dip means a small planet. And we started from a low threshold in two versions of the light curves and then measured the raw pixels, where most earlier searches stopped at a higher one.

**Limits of the search.** We can only see planets that cross their star as seen from Earth. At a period of four days that happens for about 4% of orbits around a small red dwarf, and in the habitable zone for little more than 1%. Of those that do cross, Table 3 shows how many the search finds. K2 watched most stars for about 80 days, so its search stops at 42 days. About 241,000 red dwarfs of our TESS list are still unsearched. We have not corrected for any of this, so the lists do not say how common such planets are.

## 9. Conclusions

- We found 84 planet candidates around 73 red dwarfs, 62 of them measured at 1.6 Earth radii or less. Another 42 candidates are probably too large to be rock and are listed apart. As far as we know, 79 of the 84 and 37 of the 42 are new. None is confirmed.
- Five candidates lie in or at the warm edge of the habitable zone. Marion-3 b and Marion-4 b have strong evidence.
- Marion-1, 17.9 parsecs away, has two candidates of 1.56 and 1.75 Earth radii whose transits shift against each other, as they would if the two pull on each other. Transits in the middle of 2027 would test that.
- Joining years of data in step finds candidates that single months hide. In our test on fake planets it still missed two out of three, and six out of seven in the habitable zone. Most rocky planets of nearby red dwarfs are still waiting to be found.

## Larger candidates: Marion-G

The search also found candidates that are probably too large to be rock. They passed the same tests as the others. We list them apart, with a G in the name, because the survey is about solid planets. The G stands for gas: at this size most planets are thought to carry a thick layer of it. Except where we say so, they do not count in the numbers given in the rest of this paper. A candidate goes on this list when it is wider than 1.85 Earth radii and its star has no smaller candidate of ours. Marion-G8 b is the exception. It measures 1.80 in our own light curve and 1.99 in EVEREST, and it already had its number. There are 42 of them around 40 stars. As far as we know, 37 are new. Others had seen Marion-G10 b, G11 b, G12 b, G14 b and G38 b before us (Section 4). The evidence is strong for 8, fair for 20 and thin for 14.

**Table 10. The larger candidates.** Units, epochs and evidence grades are as in Tables 5 and 6. The depth is the square of the radius ratio, so the dips of K2 candidates that may graze are much shallower than listed. The position of Marion-G31, from the Kepler field, is for epoch 2017.5.

| Name | Star | RA (°) | Dec (°) | Mag | Distance (pc) | Period (days) | Mid-transit (BJD − 2,450,000) | Depth (%) | Planet radius | Light | Evidence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-G1 b | TIC 421939803 | 343.5253 | −72.1910 | 13.4 | 50.6 | 22.255239(54) | 9853.8835(28) | 0.49 | 2.38 +0.27 −0.23 | 0.78 | thin |
| Marion-G2 b | EPIC 247289281 | 72.7120 | 20.4550 | 16.0 | 148 | 16.2869(22) | 7858.0544(34) | 0.43 | 2.20 +0.18 −0.17 | 1.63 | fair |
| Marion-G3 b | TIC 66669662 | 39.2536 | −15.5174 | 13.1 | 64.3 | 14.936795(47) | 10300.9408(32) | 0.32 | 1.96 +0.18 −0.18 | 2.2 | fair |
| Marion-G4 b | EPIC 211799108 | 126.1520 | 17.3046 | 15.3 | 104 | 9.43573(4) | 7202.8051(41) | 0.42 | 2.15 +0.14 −0.14 | 3.2 | strong |
| Marion-G5 b | TIC 52280726 | 99.8053 | −33.2756 | 13.3 | 82.0 | 6.976758(18) | 10073.4369(25) | 0.34 | 2.27 +0.16 −0.16 | 7.3 | fair |
| Marion-G5 c | TIC 52280726 | 99.8053 | −33.2756 | 13.3 | 82.0 | 12.772856(36) | 9881.8335(38) | 0.32 | 2.31 +0.22 −0.21 | 3.2 | fair |
| Marion-G6 b | TIC 382526856 | 117.7622 | −63.6369 | 14.2 | 115 | 10.561007(48) | 9677.9825(41) | 0.25 | 1.95 +0.15 −0.15 | 3.8 | fair |
| Marion-G7 b | EPIC 249944952 | 227.5359 | −16.1105 | 16.0 | 140 | 5.75210(38) | 8036.4949(19) | 1.16 | 2.65 +3.27 −0.59 | 4.0 | fair |
| Marion-G8 b | EPIC 212194970 | 129.8427 | 24.1417 | 14.9 | 107 | 9.4063(12) | 8135.8413(32) | 0.25 | 1.80 +0.28 −0.26 | 4.2 | fair |
| Marion-G9 b | TIC 324922382 | 330.3893 | 53.8634 | 12.4 | 48.1 | 8.514798(25) | 10071.1481(16) | 0.30 | 2.07 +0.18 −0.18 | 4.8 | strong |
| Marion-G10 b | EPIC 210937963 | 59.9725 | 21.9920 | 15.4 | 116 | 7.541484(25) | 7095.7610(15) | 0.37 | 2.99 +0.38 −0.25 | 8.7 | strong |
| Marion-G11 b | EPIC 220651921 | 12.7713 | 10.2261 | 15.4 | 209 | 7.02808(76) | 7432.2855(32) | 0.20 | 2.20 +0.16 −0.15 | 11 | fair |
| Marion-G12 b | EPIC 201151172 | 181.6082 | −5.2682 | 15.1 | 136 | 1.86272(15) | 7624.0391(14) | 0.14 | 1.91 +0.59 −0.26 | 61 | fair |
| Marion-G13 b | TIC 68765545 | 281.4307 | 32.7254 | 13.9 | 94.0 | 3.537379(12) | 10042.9993(13) | 0.80 | 3.61 +0.23 −0.22 | 17 | strong |
| Marion-G14 b | TIC 178447739 | 164.7437 | −43.0641 | 14.5 | 73.1 | 2.2022133(37) | 10114.7990(18) | 0.97 | 2.48 +0.19 −0.18 | 14 | strong |
| Marion-G15 b | EPIC 206344313 | 337.0779 | −7.5420 | 16.0 | 332 | 2.45779(28) | 7012.1507(20) | 0.11 | 2.20 +0.14 −0.13 | 97 | strong |
| Marion-G16 b | EPIC 212727036 | 207.5407 | −7.5847 | 16.3 | 328 | 1.393640(98) | 8212.6426(14) | 0.21 | 2.59 +0.17 −0.16 | 119 | strong |
| Marion-G17 b | EPIC 211384984 | 132.2368 | 11.4028 | 15.3 | 179 | 1.1558750(36) | 7202.1449(19) | 0.10 | 1.87 +2.54 −0.63 | 198 | strong |
| Marion-G18 b | TIC 47673683 | 279.2341 | 48.1341 | 15.1 | 72.0 | 2.4435568(35) | 9994.1741(7) | 2.00 | 3.72 +1.28 −0.47 | 8.3 | fair |
| Marion-G19 b | TIC 362217726 | 285.6044 | 78.3340 | 14.8 | 140 | 6.006277(23) | 9699.6506(18) | 0.64 | 3.04 +0.23 −0.23 | 6.9 | fair |
| Marion-G20 b | TIC 149216550 | 82.1704 | −63.5858 | 15.6 | 72.0 | 4.2434099(74) | 9613.8481(15) | 0.96 | 1.88 +0.13 −0.13 | 2.9 | fair |
| Marion-G22 b | TIC 336543173 | 334.6868 | 65.7158 | 14.1 | 97.8 | 5.946258(23) | 9825.1038(24) | 0.65 | 3.02 +0.28 −0.27 | 7.1 | fair |
| Marion-G23 b | EPIC 246313886 | 353.7832 | −2.7844 | 14.5 | 157 | 3.70724(19) | 7777.9031(14) | 0.17 | 2.36 +2.82 −0.59 | 42 | fair |
| Marion-G24 b | EPIC 228983588 | 191.1441 | −1.7863 | 15.6 | 288 | 4.35928(37) | 7623.6131(15) | 0.26 | 3.20 +0.82 −0.41 | 34 | fair |
| Marion-G25 b | EPIC 201799484 | 170.5121 | 5.3568 | 16.1 | 418 | 8.4828(19) | 6850.6011(53) | 0.12 | 2.20 +0.26 −0.21 | 19 | fair |
| Marion-G26 b | EPIC 201712332 | 171.9197 | 3.8482 | 16.5 | 258 | 16.5157(26) | 6856.3526(37) | 0.22 | 2.57 +0.20 −0.19 | 3.6 | fair |
| Marion-G27 b | EPIC 249693905 | 234.8114 | −19.3102 | 15.4 | 243 | 28.4546(92) | 8034.1416(77) | 0.09 | 1.96 +0.17 −0.18 | 3.0 | fair |
| Marion-G28 b | EPIC 246156334 | 351.3757 | −5.9283 | 15.3 | 307 | 8.0623(11) | 7776.4538(31) | 0.25 | 3.41 +3.83 −0.92 | 24 | fair |
| Marion-G29 b | EPIC 201446187 | 170.1463 | −0.2738 | 16.3 | 456 | 9.6343(26) | 6850.6133(65) | 0.16 | 2.58 +0.18 −0.18 | 18 | fair |
| Marion-G29 c | EPIC 201446187 | 170.1463 | −0.2738 | 16.3 | 456 | 21.8028(74) | 6863.3290(96) | 0.17 | 2.70 +0.44 −0.40 | 5.9 | thin |
| Marion-G30 b | EPIC 228792322 | 185.0459 | −7.0995 | 15.7 | 314 | 10.5857(13) | 7626.1963(32) | 0.22 | 2.80 +0.22 −0.24 | 11 | thin |
| Marion-G31 b | KIC 9136993 | 282.8879 | 45.5194 | 16.7 | 304 | 10.0754(18) | 5517.4144(43) | 0.18 | 1.99 +0.19 −0.18 | 7.0 | thin |
| Marion-G32 b | EPIC 212576821 | 199.8041 | −11.0973 | 15.9 | 369 | 1.92209(24) | 8213.9382(22) | 0.10 | 2.03 +0.22 −0.21 | 125 | thin |
| Marion-G33 b | EPIC 201218579 | 180.5456 | −3.6851 | 14.2 | 137 | 11.9868(52) | 7630.3802(41) | 0.13 | 2.24 +2.08 −0.47 | 9.1 | thin |
| Marion-G34 b | TIC 198280477 | 250.2434 | 60.2199 | 14.9 | 147 | 8.118689(42) | 9738.3720(23) | 0.48 | 2.97 +0.30 −0.29 | 4.5 | thin |
| Marion-G35 b | EPIC 249325034 | 231.2813 | −24.0328 | 16.0 | 297 | 21.4320(39) | 8043.0063(43) | 0.20 | 2.55 +0.20 −0.20 | 3.2 | thin |
| Marion-G36 b | EPIC 206062992 | 335.4531 | −13.0743 | 16.1 | 323 | 11.0803(28) | 7009.5626(47) | 0.15 | 2.13 +0.18 −0.17 | 9.6 | thin |
| Marion-G37 b | EPIC 219801434 | 288.9703 | −15.7694 | 15.4 | 264 | 8.3221(15) | 7339.9913(45) | 0.14 | 2.42 +0.36 −0.30 | 18 | thin |
| Marion-G38 b | EPIC 210495066 | 60.3094 | 15.3280 | 14.7 | 140 | 1.94871(14) | 7097.1943(16) | 0.17 | 2.23 +3.64 −0.94 | 76 | thin |
| Marion-G39 b | EPIC 212836621 | 205.6829 | −4.3423 | 14.9 | 213 | 18.8520(45) | 8217.5243(46) | 0.10 | 2.04 +0.16 −0.15 | 5.4 | thin |
| Marion-G40 b | EPIC 246040542 | 358.3351 | −8.4695 | 14.8 | 176 | 11.1422(15) | 7771.8852(24) | 0.19 | 2.40 +0.18 −0.18 | 6.4 | thin |
| Marion-G41 b | EPIC 228764720 | 191.4088 | −8.2753 | 15.7 | 285 | 2.66836(51) | 7624.776(4) | 0.11 | 2.00 +0.62 −0.45 | 59 | thin |

![Folded transits of the larger candidates](../../figures/paper_1_figure_5_transits_marion_g.png){width=6.6in}

**Figure 5.** Transits of the larger candidates, drawn as in Figure 1.

- **Marion-G1 b** lies inside the habitable zone, with 78% of Earth’s light. A planet of that size probably has no solid surface to stand on.
- **Marion-G18 b** blocks 2.0% of the light of a star only a fifth as wide as the Sun. It is the deepest transit of the survey.
- **Marion-G19 b.** Gaia DR4 lists this star as a close pair with an orbit of 16.35 days. The case is weak, at 1.7σ. But if it is true, a planet with a year of 6.0 days could not last there. Two or three spectra would settle it.
- **Marion-G13 b and Marion-G34 b** each have another star close by, 2.5 and 5.4 arcseconds away. TESS cannot tell the stars apart, but Gaia can, and it happened to measure each neighbor once during a dip. The one of G13 would have had to lose 2.4% of its light, and it was steady (0.1 ± 0.35%). The one of G34 would have had to lose 6.4%, and it lost 0.8 ± 1.7%. So the dips belong to the brighter stars, clearly for G13 and very likely for G34, though each case rests on a single measurement.
- **Marion-G12 b.** TESS sees dips at its times that are more than three times too deep, though with a large error.
- **Marion-G29** has two candidates, at 9.63 and 21.80 days.
- **Marion-G37 b** has a faint star 5.9 arcseconds away, which would have to lose 5.5% of its light to make the dips. The raw pixels do not rule it out.
- **Marion-G38 b** has a period of 46.8 hours, eight turns of the thruster rhythm of K2, but its dips are as deep far from the firings as near them. They last half an hour, so the planet would only graze its star, while the known candidate of this star at 3.74 days crosses near its middle. The two orbits would have to be tilted against each other by 3 to 5 degrees, more than the 1 to 2 degrees that are usual in such systems ([Fabrycky et al. 2014](https://arxiv.org/abs/1202.6328)).
- **Grazing transits.** Marion-G7 b, G17 b, G18 b, G23 b, G28 b, G33 b and G38 b may only graze their stars. By the middle values of the fits, G18 b, G23 b and G38 b do. The radii of all seven are middle values with wide errors, and the planets could be much larger.
- **Companions.** Others had found candidates at other periods around Marion-G15 at 5.23 days (Kruse et al. 2019), Marion-G38 at 3.74 days ([zoo3hans, April 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/subjects/7630186); [ProtoJeb21, May 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=569174); [Rodríguez Martínez et al. 2019](https://doi.org/10.3847/1538-3881/ab3347); Kruse et al. 2019), Marion-G39 at 2.79 days (Aggarwal 2026), Marion-G23 at 1.83 days ([Castro González et al. 2020](https://arxiv.org/abs/2007.12744)) and Marion-G24 at 9.33 days ([Santoni 2026](https://doi.org/10.5281/zenodo.25456850)).

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Marion Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Other instances of the same model carried out the second check in Section 4, the blind check of the timing in Section 7, parts of the K2 search and the search for earlier reports. They may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for the TESS, K2 and Kepler data, the ESA Gaia archive, IRSA for ZTF and 2MASS, and LAMOST for the speeds of Marion-18. The lists of earlier finds come from the NASA Exoplanet Archive, ExoFOP, Zenodo, GitHub, arXiv, the forums of Planet Hunters and Zooniverse, and three theses. A data package, Marion Survey Data Release 1, goes with this paper. It holds the tables, the light curves of every candidate star, every single dip we measured, the result of each check, and the code. It is public, with the packages of the later papers, at [github.com/ogienet/marion-survey](https://github.com/ogienet/marion-survey).

**Acknowledgments.** This work uses data from the TESS, Kepler and K2 missions, which were funded by NASA's Science Mission Directorate and obtained from the MAST archive at the Space Telescope Science Institute; from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium; from the Zwicky Transient Facility, supported by the U.S. National Science Foundation and an international partnership; from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and the National Science Foundation; and from the Guoshoujing Telescope (LAMOST), a National Major Scientific Project built by the Chinese Academy of Sciences and operated by its National Astronomical Observatories. It made use of the NASA/IPAC Infrared Science Archive, the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, all operated by Caltech under contract with NASA. Papers were read through arXiv and alphaXiv. Software: astropy, batman, matplotlib, numba, numpy, pandas, REBOUND ([Rein & Liu 2012](https://arxiv.org/abs/1110.4876)), scipy and TRICERATOPS.

## Changes in version 5

- **Raw signals of others.** Section 4 names Derek Gathright, whose files have the signals of Marion-19 b, 22 b and 32 b. No candidate and no number has changed.

## Changes in version 4

- **Marion-22 b is open.** We no longer count it as new, because a large telescope had looked at its star before us. The fourth paper of this survey (Peyton 2026d) gives a signal no number for the same reason, and now one rule holds for all. So 79 of the 84 on the main list are new as far as we know, not 80.
- **Earlier reports.** Version 3 said that no list that we know has the signals of Table 12. Volunteers had posted two of them, and a third one is open. Of the six signals in the thesis of Hidalgo Soto (2020), volunteers had posted three before, not two. The known candidates at other periods around Marion-46, Marion-65 and Marion-G38 have earlier finders than the people whom we had named.
- **A list of stars with dips.** Section 4 now says that the stars of Marion-28 and Marion-35 are on the long list of Kostov et al. (2025). It also tells what we found in NASA's light of them.
- **Sizes.** “Three of the 62 may be larger” now says “at least three”, because some of the others belong to close pairs of stars. Section 8 names four candidates that would be too large for the main list by one measurement.
- **One word.** Section 8 spoke of planets where it means candidates.

No measured number of a candidate changed.

## Changes in version 3

- **Credit.** Others had seen nine candidates before us: Marion-10 c, 56 b, 57 b, 72 b, G10 b, G11 b, G12 b, G14 b and G38 b. Section 4 names them, and we no longer count the nine as new. Volunteers also had some signals of Table 11 and the companions of Marion-57, 65 and G38 earlier than the people whom we had named, and de Leon had the one of Marion-72.
- **Second stars.** New notes on Marion-9, 18, 44, 66, 67, G19 and G37. Marion-18 is probably a triple star, so doubt Marion-18 b first. Marion-44 b may circle the companion of its star.
- **Sharp images.** The note on Marion-22 says that somebody may have seen the dips before us.
- **Neighbors in the TESS pixels.** We measured all TESS candidates but those of Marion-1 again from the pixels (Section 8). The sizes stay as they are. The notes on Marion-12, 41, 43, 56, G13 and G34 have the news.
- **Grazing.** The word was too strong for some candidates. By the middle values, only four of the ten in this paper graze their stars.
- **Lists.** The public files of Kapoor (2026) name none of the stars on our two lists of candidates.
- **Sizes that are not safe.** The note above Table 6 names Marion-10 c and 37 b.

No candidate was added or removed.

## Changes in version 2

- **Marion-1.** New sizes and masses for both candidates, a wider forecast for 2027, and a word on the pulsating neighbor. Marion-1 c now lies above 1.6 Earth radii, so 62 candidates stay below that limit instead of 63.
- **Grazing transits.** The first version called ten radii lower limits. They are middle values, and the tables now give their errors.
- **Sizes.** A paragraph in Section 5 says that the planets of K2 stars come out 5% smaller in the EVEREST light. Section 8 names ten TESS stars whose neighbors make the sizes less certain.
- **Checks.** Section 4 now names the eight TESS candidates that lack good light from another team, and it says where our rules were uneven. Section 8 says at which limit the noise was counted.
- **Credit.** The other signal of Marion-34 was found by colindm. ProtoJeb21 probably saw Marion-10 c first. Four lists that we could not read are named.
- **Stars.** Notes on the ages of Marion-16, 37, 45 and 74, on the close pairs of stars, and on Marion-45 b, 48 b, 67 b and G38 b.
- **Data.** The data package is public.

## Appendix: signals set aside

**Table 11. Signals that others reported first.** Our search found them too, and they passed most of our tests. The credit belongs to the people named. For the last six rows we give the name that we had used before we found the earlier report.

| Star | Period (days) | First reported by |
| --- | --- | --- |
| TIC 4301086 | 19.0 | [Kapoor, November 2026](https://github.com/RajveerKapoor/space/pull/2) |
| TIC 198207255 | 8.99 | [Kapoor, November 2026](https://github.com/RajveerKapoor/space/commit/d2606ded6997e373d659e0785bb6f54c0a7c5523) |
| TIC 189017508 | 5.67 | [Patel, December 2026](https://doi.org/10.5281/zenodo.25028289) |
| TIC 366760231 | 1.14 | [Park, November 2026](https://doi.org/10.5281/zenodo.24296306) |
| TIC 308267017 | 0.50 and 6.70 | [Claybrook, November 2026](https://doi.org/10.5281/zenodo.24733521) |
| EPIC 220266255 | 20.3 | [Vidar87, July 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=663496), and [A. Paliwal, October 2026](https://github.com/advaitpaliwal/EPIC220266255). We could not open Paliwal’s page, so the period there may differ. |
| EPIC 247455141 | 3.07, 5.46 and 9.36 | [Vidar87, February 2018](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/550521?comment=912868), and [A. Paliwal, October 2026](https://github.com/advaitpaliwal/EPIC247455141) |
| EPIC 248780202 | 1.93 and 3.05 | [A. Paliwal, October 2026](https://github.com/advaitpaliwal/EPIC248780202) |
| EPIC 206215704 | 2.91 | [Vidar87, September 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=735059), and [Adams et al. 2021](https://arxiv.org/abs/2011.11698) |
| EPIC 201461352, 201796374 and 211828293 | 0.70, 0.41 and 0.70 | [Adams et al. 2021](https://arxiv.org/abs/2011.11698). The last one was posted by [Vidar87, September 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=723356). |
| EPIC 211314705 (K2-354) | 5.23 and 7.23 | [Kovács 2020](https://www.aanda.org/articles/aa/pdf/2020/11/aa38726-20.pdf) |
| EPIC 248440276 | 12.1 | [Dolorous_Edd, September 2017](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l5s/#59ab45e5b94190007100026d), and [Dattilo et al. 2019](https://doi.org/10.3847/1538-3881/ab0e12) |
| EPIC 247094147 | 8.59 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-10 b. |
| EPIC 249558025 | 2.60 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-11 b. |
| EPIC 211525593 | 1.04 | [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-50 b. Dattilo et al. (2019) have it at half the period, marked as junk. |
| EPIC 246851148 | 7.27 | [zoo3hans, September 2017](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l3k), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-52 b. |
| EPIC 220522664 (K2-149) | 21.4 | [Vidar87, October 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/456532?comment=761690), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-75 b. |
| EPIC 248731669 | 14.05 | [Vidar87, December 2017](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/487915?comment=826698), [ProtoJeb21, January 2018](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l5s), and [Hidalgo Soto 2020](https://riull.ull.es/xmlui/handle/915/24297). Was Marion-G21 b. |

**Table 12. Open signals.** Each failed one of our rules, but some may still be planets. Volunteers had posted two of them before us, EPIC 211407435 and EPIC 215819745. We know of no earlier report of the others, but EPIC 235125598 is open in the same way as Marion-22 b (Section 4).

| Star | Period (days) | Why it is not on our lists |
| --- | --- | --- |
| TIC 319259160 | 34.9 | Earth-size and inside the habitable zone, but only 4σ in the second check |
| TIC 38462286 | 22.2 | Only 3.5σ in the second check |
| TIC 91641193 | 1.96 | Dips of early and recent years differ in depth |
| EPIC 205911796 | 2.201 and 5.13 | Two weak signals |
| EPIC 211407435 | 18.73 | Very clear, but it only grazes its star: a giant planet or a small star. The volunteer [zoo3hans](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/#57fd0cd5d55a0c7ea20001dc) had posted it on October 11, 2016. |
| EPIC 202137680 | 18.7 | Only two dips were known then. Now Marion-G67 b, in the third paper of this survey (Peyton 2026c) |
| EPIC 215819745 | 1.54 | Our two checks disagree on which star of a wide pair dims. The volunteer [ProtoJeb21](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk/821/320198?comment=713825) had posted it on August 30, 2017, as possible noise. Hidalgo Soto (2020) lists this period for the other star, EPIC 215819551. |
| EPIC 205224877 | 1.78 | Our two checks disagree on whether the light is lost at the star |
| EPIC 251580674 | 11.0 | Our two checks disagree on whether the light is lost at the star |
| EPIC 246766097 | 5.12 | Below 5σ in our own pixel measurement |
| EPIC 211409450 | 3.62 | Weak in the second of two campaigns |
| EPIC 201659208 | 1.96 | Doubtful in the second check |
| EPIC 248853129 | 3.01 | The star has a companion 2.4 arcseconds away, and either could dim |
| EPIC 235125598 | 25.6 | A weaker dip may sit half way between the dips. ExoFOP has sharp images and a [spectrum](https://exofop.ipac.caltech.edu/tess/target.php?id=84678157) of this star from spring 2018, so somebody may have seen the dips before us |
| EPIC 211999750 | 0.57 | Odd and even dips differ |
| KIC 8702130 | 4.75 | Five dips in a single quarter |
| KIC 5608021, 6790075, 7532381 and 8909853 | 131, 124, 92.2 and 40.0 | In habitable zones, but too close to the noise (S near 7.1) |

Four more signals turned out not to be planets of the stars we had searched. The dips of TIC 59653852 (3.42 days) and EPIC 204366783 (12.4 days) belong to other stars, 9.6 and 14 arcseconds away. EPIC 205974080 (0.95 days) is an eclipsing pair of stars, and an eclipsing pair sits 2 arcseconds from EPIC 236647192.

## References

- Adams, E. R., et al. 2021, planets with periods under a day in K2. [arXiv:2011.11698](https://arxiv.org/abs/2011.11698)
- Aggarwal 2026, occulta candidate catalogue. Zenodo, [doi:10.5281/zenodo.24440416](https://doi.org/10.5281/zenodo.24440416)
- Borucki, W. J., et al. 2010, Kepler. [doi:10.1126/science.1185402](https://doi.org/10.1126/science.1185402)
- Caldwell, D. A., et al. 2020, TESS-SPOC light curves. [arXiv:2011.05495](https://arxiv.org/abs/2011.05495)
- Cao, E. B. 2026, a catalog of 32,651 TESS signals (files closed to readers). Zenodo, [doi:10.5281/zenodo.24233587](https://doi.org/10.5281/zenodo.24233587)
- Castro González, A., et al. 2020, planet candidates of cool dwarfs in K2 campaigns 12 to 15. [arXiv:2007.12744](https://arxiv.org/abs/2007.12744)
- Claybrook 2026, small planet candidates around nearby K and M dwarfs. Zenodo, [doi:10.5281/zenodo.24733521](https://doi.org/10.5281/zenodo.24733521)
- creatiive 2026, a signal of TIC 230112016. [Forum of Planet Hunters TESS](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2110/4154908?comment=6780005), October 13, 2026
- Crockett 2026, catalog of TESS candidates and raw signals. Zenodo, [doi:10.5281/zenodo.23934729](https://doi.org/10.5281/zenodo.23934729)
- Dai, V., & Dai, J. 2026, Astronomy - Exoplanets Campaign (a search of TESS light curves). Zenodo, [doi:10.5281/zenodo.25390960](https://doi.org/10.5281/zenodo.25390960)
- Dattilo, A., et al. 2019, AJ, 157, 169. [doi:10.3847/1538-3881/ab0e12](https://doi.org/10.3847/1538-3881/ab0e12)
- de Leon, J. P. 2021, Discovery and characterization of transiting exoplanets with diverse radii and ages, thesis, University of Tokyo. [doi:10.15083/0002006678](https://doi.org/10.15083/0002006678)
- del Alcázar, M., del Ser, D., & Fors, O. 2021, TFAW K2 survey: an insight into a few hundreds of new Earth-sized planetary candidates. Zenodo, [doi:10.5281/zenodo.4728131](https://doi.org/10.5281/zenodo.4728131)
- Doos, A. W. 2026, planet claims from TESS archives. [skydex.org](https://skydex.org/tess-archival-confirmations-2026)
- Dressing, C. D., & Charbonneau, D. 2015, planets of small stars. [arXiv:1501.01623](https://arxiv.org/abs/1501.01623)
- Eschen, Y. N. E., & Kunimoto, M. 2024, planet candidates of TESS M dwarfs. [arXiv:2406.06688](https://arxiv.org/abs/2406.06688)
- Exoplanet Explorers volunteers 2017 and 2018, remarks on signals of K2. [zooniverse.org](https://www.zooniverse.org/projects/ianc2/exoplanet-explorers/talk)
- Fabrycky, D. C., et al. 2012, confirmation of planets by transit times. [arXiv:1201.5415](https://arxiv.org/abs/1201.5415)
- Fabrycky, D. C., et al. 2014, architecture of the multi-planet systems of Kepler. [arXiv:1202.6328](https://arxiv.org/abs/1202.6328)
- Faschian 2026, transit search of TESS red dwarfs. [arXiv:2612.26493](https://arxiv.org/abs/2612.26493)
- Faschian, M. 2026b, vetting sheet of TIC 178447739, December 12, 2026. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=178447739)
- Gagné, J., et al. 2018, BANYAN XI, members of young groups near the Sun. [arXiv:1801.09051](https://arxiv.org/abs/1801.09051)
- Gagné, J., & Faherty, J. K. 2018, BANYAN XIII, young groups in Gaia Data Release 2. [arXiv:1805.11715](https://arxiv.org/abs/1805.11715)
- Gaia Collaboration 2016, the Gaia mission. [arXiv:1609.04153](https://arxiv.org/abs/1609.04153)
- Gaia Collaboration 2026, Gaia Data Release 4. [ESA](https://www.cosmos.esa.int/web/gaia/data-release-4)
- Gathright, D. 2026, Transit Trials, raw signals of TESS stars, November 25 to 27, 2026. [github.com](https://github.com/derek/transit-trials)
- Giacalone, S., et al. 2021, TRICERATOPS. [arXiv:2002.00691](https://arxiv.org/abs/2002.00691)
- Gillis, E., et al. 2026, planets of mid-to-late M dwarfs. [arXiv:2602.23364](https://arxiv.org/abs/2602.23364)
- Hidalgo Soto, D. 2020, detection and characterization of exoplanets with space telescopes, PhD thesis (in Spanish), Universidad de La Laguna. [riull.ull.es](https://riull.ull.es/xmlui/handle/915/24297)
- Howell, S. B., et al. 2014, the K2 mission. [arXiv:1402.5163](https://arxiv.org/abs/1402.5163)
- Huang, C. X., et al. 2020, Quick-Look Pipeline light curves. [arXiv:2011.06459](https://arxiv.org/abs/2011.06459)
- Hunt, E. L., & Reffert, S. 2023, star clusters in Gaia Data Release 3. [arXiv:2303.13424](https://arxiv.org/abs/2303.13424)
- Kapoor 2026, search logs. GitHub, [RajveerKapoor/space](https://github.com/RajveerKapoor/space)
- Kopparapu, R. K., et al. 2014, habitable zones and planet mass. [arXiv:1404.5292](https://arxiv.org/abs/1404.5292)
- Kostov, V. B., et al. 2025, eclipsing pairs of stars in TESS light, and a list of stars with dips. [arXiv:2506.05631](https://arxiv.org/abs/2506.05631). The list of 872,720 stars is its table 2, [VizieR J/ApJS/279/50](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/279/50)
- Kovács, G. 2020, A&A, 643, A169. [Full text](https://www.aanda.org/articles/aa/pdf/2020/11/aa38726-20.pdf)
- Kovács, G., Zucker, S., & Mazeh, T. 2002, box least squares. [arXiv:astro-ph/0206099](https://arxiv.org/abs/astro-ph/0206099)
- Kraus, A. L., et al. 2014, members of the Tucana-Horologium group. [arXiv:1403.0050](https://arxiv.org/abs/1403.0050)
- Kriebel 2026, search of faint TESS red dwarfs. Zenodo, [doi:10.5281/zenodo.25468603](https://doi.org/10.5281/zenodo.25468603)
- Kruse, E., et al. 2019, planet candidates of K2 campaigns 0 to 8. [arXiv:1907.10806](https://arxiv.org/abs/1907.10806)
- Kunimoto, M., et al. 2022, TESS faint star search. [arXiv:2112.02176](https://arxiv.org/abs/2112.02176)
- Lafarga, M., et al. 2026, RAVEN planet candidates. [arXiv:2603.22597](https://arxiv.org/abs/2603.22597)
- LAMOST 2025, Data Release 12. [lamost.org](https://www.lamost.org/dr12/)
- Lastovka, M., et al. 2026, transit search in the ULTRASAT fields. [arXiv:2610.28518](https://arxiv.org/abs/2610.28518)
- Lithwick, Y., Xie, J., & Wu, Y. 2012, masses from transit times. [arXiv:1207.4192](https://arxiv.org/abs/1207.4192)
- Luger, R., et al. 2018, EVEREST. [arXiv:1702.05488](https://arxiv.org/abs/1702.05488)
- Mann, A. W., et al. 2015, radii and temperatures of M dwarfs. [arXiv:1501.01635](https://arxiv.org/abs/1501.01635)
- Mann, A. W., et al. 2019, masses of M dwarfs. [arXiv:1811.06938](https://arxiv.org/abs/1811.06938)
- Masci, F. J., et al. 2019, ZTF data processing. [arXiv:1902.01872](https://arxiv.org/abs/1902.01872)
- Mason, B. D., et al. 2001, Washington Double Star Catalog. [doi:10.1086/323920](https://doi.org/10.1086/323920)
- Paliwal, A. 2026, candidate pages. GitHub, [advaitpaliwal](https://github.com/advaitpaliwal/EPIC247455141)
- Park 2026, planet candidates of M dwarfs. Zenodo, [doi:10.5281/zenodo.24296306](https://doi.org/10.5281/zenodo.24296306)
- Patel 2026, TIC 189017508. Zenodo, [doi:10.5281/zenodo.25028289](https://doi.org/10.5281/zenodo.25028289)
- Pecaut, M. J., & Mamajek, E. E. 2013, colors and temperatures of dwarf stars. [arXiv:1307.2657](https://arxiv.org/abs/1307.2657)
- Peyton, J. 2026b, The Marion Survey II: planet candidates around orange and sun-like stars watched by K2, with Data Release 2 (second paper)
- Peyton, J. 2026c, The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2, with Data Release 3 (third paper)
- Peyton, J. 2026d, [The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited), with Data Release 4 (fourth paper)
- Planet Hunters volunteers 2015 to 2018, K2 finds of campaigns 0 to 19. [talk.planethunters.org](https://talk.planethunters.org/boards/BPH0000007)
- ProtoJeb21 2021, list of K2 planet candidates, April 2021. [forum.kerbalspaceprogram.com](https://forum.kerbalspaceprogram.com/topic/201407-wip-kopernicus-1122-citizen-science-planet-pack/)
- Rein, H., & Liu, S.-F. 2012, REBOUND. [arXiv:1110.4876](https://arxiv.org/abs/1110.4876)
- Ricker, G. R., et al. 2015, TESS. [arXiv:1406.0151](https://arxiv.org/abs/1406.0151)
- Robling 2026, planet hunting pages. [jackrobling.github.io](https://jackrobling.github.io/planet-hunting)
- Rodríguez Martínez, R., et al. 2019, low-mass planet hosts of K2. [doi:10.3847/1538-3881/ab3347](https://doi.org/10.3847/1538-3881/ab3347)
- Rogers, L. A. 2015, most planets above 1.6 Earth radii are not rocky. [arXiv:1407.4457](https://arxiv.org/abs/1407.4457)
- Santoni 2026, two candidates of K2 campaign 10. Zenodo, [doi:10.5281/zenodo.25456850](https://doi.org/10.5281/zenodo.25456850)
- Skrutskie, M. F., et al. 2006, 2MASS. [doi:10.1086/498708](https://doi.org/10.1086/498708)
- Stassun, K. G., et al. 2019, TESS Input Catalog. [arXiv:1905.10694](https://arxiv.org/abs/1905.10694)
- Valizadegan, H., et al. 2025, ExoMiner++. [arXiv:2502.09790](https://arxiv.org/abs/2502.09790)
- Vanderburg, A., & Johnson, J. A. 2014, K2SFF. [arXiv:1408.3853](https://arxiv.org/abs/1408.3853)
- Weishaupt, H. N. H. 2018, Implementing a pipeline to search for transiting exoplanets, master’s thesis, Linnaeus University. [diva-portal.org](https://lnu.diva-portal.org/smash/get/diva2:1270701/FULLTEXT01)
- Zeng, L., Sasselov, D. D., & Jacobsen, S. B. 2016, masses and radii of rocky planets. [arXiv:1512.08827](https://arxiv.org/abs/1512.08827)
