# The Marion Survey: 227 planet candidates in K2, TESS and Kepler data

This repository goes with four papers, posted on alphaXiv on December 24, 2026 and last corrected on December 26. Each link leads to the newest version, and the older ones stay online:

1. [The Marion Survey: rocky planet candidates around red dwarfs](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates)
2. [The Marion Survey II: planet candidates around orange and sun-like stars watched by K2](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2)
3. [The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2)
4. [The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited)

**These are candidates, not confirmed planets.** No mass has been measured with a telescope, and no professional astronomer has reviewed the work yet. By our own estimate about one in ten is noise. Pairs of stars that eclipse each other explain a few more, and about one planet in ten may circle an unseen companion of its star and be larger than listed.

**As far as we know, 201 of the 227 are new.** Others had seen 23 of them before us, four of these only probably. We learned of this only after the lists had their numbers. Volunteers saw 20 of the 23, most of them in the projects Planet Hunters and Exoplanet Explorers. The theses of H. N. H. Weishaupt (2018) and J. P. de Leon (2021) have one each, and Marc Faschian found one in December 2026. In `candidates.csv` the column `new_as_far_as_we_know` says no for them, and `earlier_hint` says who was first, when and where. Three more are open: Marion-22 b, 78 b and 81 b. Others had pointed telescopes at their stars before us, so they may have seen the dips. The column says open for these three. All 26 keep their numbers, because the numbers are in use. Signals that we knew to be reported by others before we numbered the lists are not among the 227. They are in `reported_first_by_others.csv`, with credit and links.

**Who did what.** Jason Peyton, an amateur astronomer, started the Marion Survey, asked for the search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and wrote the texts. If you find a mistake, or a signal that somebody reported before us, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)). We will credit whoever was first.

## Start here

- `candidates.csv` has one row per candidate, with position, period, transit time, sizes, test results and planet odds.
- `light_curves/` has the measured brightness of each star, one file per star.
- The `evidence` column says how much to trust a candidate. 52 are strong, 80 are fair and 95 are thin. The 13 with `weak_in_own_pixels` = yes are the first to doubt.

## Two lists

- **Main list, Marion-1 to Marion-133:** 147 candidates around 129 stars, 130 of them new as far as we know. 119 of the 147 have radii of 1.6 Earth radii or less, so they may be solid rock. At least five of these may be larger than that: Marion-37 b, 44 b, 62 b, 98 b and 112 b. Others belong to close pairs of stars, or most likely do, and could be larger as well: Marion-18 b, 81 b, 99 b and 110 b, for example.
- **G list, Marion-G1 to Marion-G77:** 80 candidates around 76 stars where we found only larger ones, 71 of them new as far as we know. They are probably wrapped in gas.

A number is never changed or used again. Marion-10 b, 11, 50, 52, 75 and G21 are missing because others had listed those signals first.

Eleven candidates get between a quarter and 1.4 times as much light as Earth:

| Name | Star | Radius (Earth = 1) | Year (days) | Light (Earth = 1) | Habitable zone | Distance (light-years) | Evidence |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Marion-3 b | EPIC 212609826 | 1.64 | 17.95 | 0.77 | inside | 221 | strong |
| Marion-4 c | EPIC 211904757 | 1.41 | 75.67 | 0.29 | inside, outer part | 259 | strong |
| Marion-4 b | EPIC 211904757 | 1.29 | 26.67 | 1.16 | warm edge | 259 | strong |
| Marion-2 d | EPIC 212792259 | 1.46 | 13.85 | 1.37 | warm edge | 407 | fair |
| Marion-6 c | TIC 118391363 | 1.47 | 25.94 | 1.04 | warm edge | 139 | thin |
| Marion-44 b | TIC 265349929 | 1.60 | 22.40 | 0.87 | inside | 162 | thin |
| Marion-G74 b | EPIC 212621588 | 2.27 | 53.34 or longer | 0.52 or less | inside | 232 | strong |
| Marion-G75 b | EPIC 211407372 | 2.35 | 42.58 | 1.06 | warm edge | 349 | strong |
| Marion-G68 b | EPIC 246264910 | 2.24 | 59.73 | 0.78 | inside | 569 | fair |
| Marion-G1 b | TIC 421939803 | 2.38 | 22.26 | 0.78 | inside | 165 | thin |
| Marion-G73 b | EPIC 212297550 | 2.38 | 21.48 | 1.01 | warm edge | 402 | thin |

## Releases

| Release | Date | Stars searched | Candidates |
| --- | --- | --- | --- |
| Data Release 1 | December 24, 2026 | Red dwarfs in TESS, K2 and Kepler data | 126: Marion-1 to Marion-77 and Marion-G1 to Marion-G41 |
| Data Release 2 | December 24, 2026 | Orange and sun-like stars in K2 data, more red dwarfs in TESS data | 66: Marion-78 to Marion-116 and Marion-G42 to Marion-G62 |
| Data Release 3 | December 24, 2026 | Faint signals of red dwarfs and planets with long years, in K2 data | 27: Marion-117 to Marion-132 and Marion-G63 to Marion-G73 |
| Data Release 4 | December 24, 2026 | Stars that K2 watched more than once, all visits together | 8: Marion-4 c, Marion-83 c, Marion-133 b, Marion-G15 c, Marion-G74 b, Marion-G75 b, Marion-G76 c and Marion-G77 b |

With these four releases the Marion Survey is complete. The search goes on under a new name, as the [Maxwell Survey](https://github.com/ogienet/maxwell-survey). [Its first paper](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs), with 11 candidates from the first Kepler field, was posted on December 26, 2026. Published files here are not changed without a note in the next section.

## Corrections since the papers were posted

New versions of the papers, posted from December 24 to 27, 2026, have these corrections in them. Each paper lists its changes near the end.

**December 27, 2026**

- **Raw signals in another project.** Marion-19 b, 22 b and 32 b are also among the raw signals in the files of Derek Gathright's project [Transit Trials](https://github.com/derek/transit-trials) (files of November 25 to 27, 2026). Marion-19 b and 32 b failed the program's own tests, the signal of Marion-22 b is only the fifth strongest at its star, and we found no claim about any of the three there. Version 5 of paper I says so. No candidate and no number has changed.

**December 26, 2026**

- **Credit for two more candidates.** Volunteers of Exoplanet Explorers had marked Marion-111 b and Marion-G75 b in 2017, both at half the year that we give. JohnVSavage was the first to mark the signal of Marion-111 b, antonucci_alessandro that of Marion-G75 b. We no longer count the two as new.
- **Three candidates are open.** Others had pointed telescopes at the stars of Marion-22 b, 78 b and 81 b before us, and we know of no other reason for that. We no longer count the three as new either. So 201 candidates are new as far as we know, not 206. EPIC 235125598, a signal without a number, is open in the same way.
- **K2-251 b.** Paper III says that the year of this known planet is twice the listed one. The volunteer Dolorous_Edd had given the right year in February 2017, before the papers that we had named. Dolorous_Edd also posted the two dips of the bright double star EPIC 236344753 in July 2017.
- **Earlier finders of other signals.** Volunteers had noted eight signals of `signals_set_aside.csv` before us, and one dip each of two more. Three rows of `reported_first_by_others.csv` have better credits, too. The known candidates at other periods around Marion-46, 65, 101 and G38 have earlier finders than the people whom we had named. Papers I and II name them now.
- **A list of stars with dips.** The stars of Marion-28, 35 and 98 are on a list of 872,720 stars by [Kostov et al. (2025)](https://arxiv.org/abs/2506.05631), whose program saw dips in their TESS light that look like eclipses. The list was not checked. We searched NASA's light of the three stars and found no deep dips that repeat. `data_release_2/tess_light_of_flagged_stars.csv` has the numbers.
- **Sizes.** The main list ends at 1.85 Earth radii. In the smaller circle of our pixel test Marion-19 b, 25 b and 43 b would be larger than that, and in the wider one Marion-32 b would. None of them is too large in both, so they stay where they are. Paper I and `candidates.csv` say so now.
- **Marion-4 c.** Paper IV said that it would be the sixth small planet with half of Earth's light or less. Whether a few known planets, such as Kepler-1229 b, belong to this kind depends on the study. The paper now gives the values that differ. The key of its Figure 4 no longer calls all eight candidates new.
- **This page.** It named the database SIMBAD among the sources. No program here asks it, so its name is gone from the list. It also spoke of three surveys, and there are five. The table of the surveys lacked three papers: VI and VII of the Peyton Survey and the first one of the Clofine Survey.
- **A new address.** The thesis of H. N. H. Weishaupt, who had Marion-G12 b before us, has moved. `candidates.csv` has the new link.

**December 25, 2026**

- **Credit for 21 candidates.** This page used to say that four candidates had probably been seen before us, Marion-10 c, 84 b, 84 c and 112 b. We now know of 17 more: Marion-4 c, 56 b, 57 b, 72 b, 83 b, 89 b, 89 c, 128 b, 133 b, G10 b, G11 b, G12 b, G14 b, G38 b, G50 b, G55 b and G69 b. We no longer count any of the 21 as new.
- **Earlier finders of known signals.** 17 rows of `reported_first_by_others.csv` now name volunteers who had posted a signal before the people whom we had named.
- **Light of neighbors.** We measured 53 TESS candidates again from the pixels. On average the new depths are 1.02 ± 0.02 times the old ones, also for the ten stars whose sizes we had called less certain (Marion-9, 12, 33, 34, 35, 42, 51, G9, G13 and G20). The sizes stay as they are. All values are in `data_release_1/pixel_test_tess.csv`.
- **Which star dims.** Gaia's own measurements clear Marion-27 b, 42 b and G13 b of a suspicion against a neighbor star, and they point to the brighter star of the pair Marion-12. For Marion-9 b and c, 34 b, 44 b, 66 b, 67 b, 92 b, 106 b, 124 b and G37 b another star could still be the source.
- **Second stars.** Marion-18 is probably a triple star, so doubt Marion-18 b first. Something massive, most likely a second star, pulls on Marion-99. The star of Marion-133 may be double.
- **Marion-56 b.** Its odd dips look deeper than its even ones, so it may be a pair of stars.
- **Titles.** The titles of papers III and IV now say “candidates”.
- **Signals that have a number now.** EPIC 202137680 (Marion-G67 b) and EPIC 248604454 at 4.141 days (Marion-83 c) have left `signals_set_aside.csv`.

**December 24, 2026**

- **Marion-1.** A second analysis took off more of the light of a neighbor star. Marion-1 b now measures 1.56 Earth radii instead of 1.33, and Marion-1 c 1.75 instead of 1.56. The two would weigh about 2.7 and 6.0 Earths. The forecast for 2027 is wider than version 1 of paper I said.
- **Sizes of the K2 candidates.** The published EVEREST light shows dips that are 10% to 15% shallower than ours. With those depths the planets would be 5% to 8% smaller.
- **Marion-G67 b.** A third dip, on March 12, 2014, makes its year 18.670 days instead of 18.653.
- **Ages.** Some stars belong to young groups or clusters: Marion-5, 16, 37, 45, 74 and 121. The papers now say so.
- **Uneven limits.** Papers I and III now say where a limit was not applied to all signals alike.
- **EPIC 248527709, 0.903 days.** zoo3hans posted this signal on Planet Hunters on December 9, 2017, before the thesis of Hidalgo Soto (2020), which was the only one that paper II named.
- **The star of Marion-34.** Its other signal, at 12.53 days, was found by the exofinder project of colindm. Doos (2026), the only one that paper I named, checked it again.
- **Radii of grazing planets.** The first versions called the radii of 17 candidates that may only graze their stars lower limits. They are the middle of a wide range. Such a planet could be much larger, and also somewhat smaller. The error columns give the range.
- **Marion-96 b.** This page used to say that the signal is weak in both published versions of the light. That was wrong, because the uncertainty of one measurement had come out four times too large. EVEREST shows it at 7.7σ and our own light at 7.0σ. Only K2SFF shows it weakly, at 1.8σ.

## Files for the whole survey

- `candidates.csv`: all 227 candidates. `list` is main or larger, and `data_release` says which part of the survey found it. The last two columns say whether somebody had seen the candidate before us. The readme files in the `data_release` folders explain each column. `light_curve` names the star's file.
- `reported_first_by_others.csv`: signals that we found on our own but that others had reported before.
- `signals_set_aside.csv`: signals that failed one of our tests and may still be planets.
- `papers/`: the four papers as PDF files, in their newest versions. `papers/source/` holds their texts in Markdown and the two programs that make the PDFs.
- `figures/`: the figures of the papers. The name starts with the number of the paper.

## Data releases

`data_release_1/` to `data_release_4/` hold the tables behind each paper: every single dip that we measured, the second checks, the tests with fake planets and with noise, a new measurement of the TESS candidates from the pixels, and the next transits in 2027. Each folder has its own `README.md` that lists the files and columns.

## Light curves

`light_curves/` has one table per star. The files are packed with gzip, and pandas opens them as they are: `pandas.read_csv("light_curves/Marion-04_EPIC_211904757.csv.gz")`. The six files that start with `other_` are stars that papers III and IV describe but that are not on our lists. A file name that ends in `_release_4` belongs to a star that already had a file. It also holds the K2SFF light curve.

| Column | Stars | Meaning |
| --- | --- | --- |
| `time_bjd` | K2, Kepler | time, BJD in the TDB scale |
| `time_btjd` | TESS | time, BJD in the TDB scale minus 2,457,000 |
| `flux`, `error` or `flux_err` | all | our own light curve, divided by the slow changes of the star, so that 1 is normal |
| `flux_everest`, `error_everest` | K2 | the published EVEREST light curve (Luger et al. 2018), cleaned in the same way |
| `flux_k2sff`, `error_k2sff` | K2, the stars of Data Release 4 and two others | the published K2SFF light curve (Vanderburg & Johnson 2014), cleaned in the same way |
| `campaign`, `quarter`, `sector` | K2, Kepler, TESS | when the star was watched |
| `exposure_min` | TESS | length of one point in minutes |

K2 points are averages of 30 minutes, which makes short dips look a little shallower and longer. For K2-116 (EPIC 206119924) use `flux_everest`, because the image of this bright star overflows and our own light loses most of its dips.

## Code

`code/` holds the programs as they were run, one folder per paper. They contain paths from the machine they ran on, so they need changes to run elsewhere. The folders that start with `second_check` hold the programs of the separate checker, which wrote its own code and did not know which signals on its lists were false.

## The five surveys

Jason Peyton's sky surveys are published in the same places: papers on alphaXiv, data [here on GitHub](https://github.com/ogienet), and every find on a wall of [ogiebo.net](https://ogiebo.net).

| Survey | What it looks for | Data | Papers |
| --- | --- | --- | --- |
| Ogiebo Survey | Giant planets that circle close to faint stars | [ogiebo-survey](https://github.com/ogienet/ogiebo-survey) | [I to III](https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates), [IV](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates), [V](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates) |
| Marion Survey | Small, rocky planets, best of all with mild light | [marion-survey](https://github.com/ogienet/marion-survey) | [I](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates), [II](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2), [III](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2), [IV](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited) |
| Peyton Survey | Oddities: stars, galaxies, radio light and spacecraft pictures that fit no pattern | [peyton-survey](https://github.com/ogienet/peyton-survey) | [I](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities), [II](https://www.alphaxiv.org/abs/2612.peyton-survey-2-euclid-ring-galaxies), [III](https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula), [IV](https://www.alphaxiv.org/abs/2612.peyton-survey-4-euclid-bent-galaxies), [V](https://www.alphaxiv.org/abs/2612.peyton-survey-5-euclid-ring-galaxies), [VI](https://www.alphaxiv.org/abs/2612.peyton-survey-6-dim-lobes-steep-radio-clouds), [VII](https://www.alphaxiv.org/abs/2612.peyton-survey-7-roman-strange-galaxies), [VIII](https://www.alphaxiv.org/abs/2612.peyton-survey-8-strange-galaxies-reticulum), [X](https://www.alphaxiv.org/abs/2612.peyton-survey-10-lens-candidates-reticulum), [XI](https://www.alphaxiv.org/abs/2612.peyton-survey-11-moving-stars-new-lights) |
| Maxwell Survey | Planets about as small as Earth, in the light of the first Kepler field | [maxwell-survey](https://github.com/ogienet/maxwell-survey) | [I](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs) |
| Clofine Survey | Things close to home. The first round found lost asteroids of NASA's impact-risk list in old pictures | [clofine-survey](https://github.com/ogienet/clofine-survey) | [I](https://www.alphaxiv.org/abs/2612.clofine-survey-i-lost-asteroids-impact-risk-list) |

**To cite a find,** give its number and the paper that lists it. `CITATION.cff` has the details, and GitHub shows them under "Cite this repository".

## Sources

K2, Kepler and TESS (MAST), EVEREST and K2SFF light curves (MAST), Gaia DR3 and DR4 (ESA archive), 2MASS and ZTF (IRSA), LAMOST, NASA Exoplanet Archive, ExoFOP, VizieR, and the forums of Planet Hunters and Exoplanet Explorers.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the data, figures, texts and code. You may use and share them if you credit the Marion Survey (Jason Peyton) and link to the paper. The code may also be used under the MIT License (`code/LICENSE`). The measurements come from public archives, which ask for their own credit: NASA K2, Kepler and TESS through MAST, and ESA Gaia.
