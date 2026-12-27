# Marion Survey, Data Release 4

**Eight planet candidates around eight stars that the K2 mission watched more than once, most of them with long years, and all the tests behind them.** None of the candidates is confirmed.

- Author: Jason Peyton ([ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)), Marion Survey, Long Beach, California (ogiebo@gmail.com)
- Date: December 24, 2026, last corrected on December 26, 2026
- Version: 1.3
- License: Creative Commons Attribution 4.0 (CC BY 4.0). Use it for anything, and name the source.

## What to know first

1. These are **candidates**. No mass has been measured with a telescope, and no professional astronomer has reviewed the work yet.
2. The best one is **Marion-4 c**: 1.41 Earth radii, a year of 75.67 days and 29% of Earth's light, around a red dwarf 259 light-years away. It lies in the outer part of the habitable zone. A second way to work out the light of its star gives 23%, close to the outer edge. Its year rests on three transits, and the telescope moved during the third one.
3. Three candidates have radii of 1.6 Earth radii or less and may be solid rock (Marion-4 c, 83 c and 133 b). The other five, on the G list, are larger and probably wrapped in gas.
4. **The year of Marion-G74 b is open.** It rests on two transits, 960.09 days apart. The 53.34 days in the tables are the shortest of 18 possible years. `years_that_remain.csv` lists them with their weights. Marion-G76 c could have twice the year that we give.
5. Evidence is strong for six candidates and thin for two (Marion-83 c and Marion-G15 c).
6. Four more candidates passed our checks, but others had seen them or signs of them before. They have no number. `reported_first_by_others.csv` names who was first. **Three of the eight had been noted before as well.** The volunteer Dolorous_Edd had Marion-133 b, with 49.56 days, and one dip of Marion-4 c in October 2016. The volunteer antonucci_alessandro marked Marion-G75 b in June 2017, at half its year. We learned that only after we had numbered them, so they keep their numbers but do not count as new.
7. Numbers go on from Data Release 3. A new candidate at a star that already has a number takes the next letter. A number is never changed or used again. The lists end with Marion-133 and Marion-G77.

## Changes in version 1.3

- `marion_g_candidates_4.csv`: a new note for Marion-G75 b, which a volunteer had marked before us. No measured number changed.
- `set_aside.csv`: the volunteer zoo3hans had noted one dip of EPIC 211754117 in 2016.
- `../candidates.csv`: the new notes of Data Releases 1, 2 and 4. The last column says open for Marion-22 b, 78 b and 81 b. No measured number changed.
- `../figures/paper_4_figure_4_radius_and_light.png`: the key no longer calls all eight candidates new.
- `../papers/`: version 4 of the paper. Its section “Changes in version 4” lists what was corrected.

## Changes in version 1.2

- `reported_first_by_others.csv`: earlier finders for three of the four entries, all of them volunteers.
- `marion_candidates_4.csv` and `marion_g_candidates_4.csv`: new notes for Marion-133 b and Marion-G74 b.
- `second_check.csv` and `second_check_two_dips.csv`: three of the eight known signals in the lists are candidates and not planets, and the column `planted` says so now.
- `../candidates.csv`: the new notes of all four releases. No measured number changed.
- `../papers/`: version 3 of the paper, with a title that says “candidates”. Its section “Changes in version 3” lists what was corrected.

## Changes in version 1.1

- `../candidates.csv`: the new sizes of Marion-1 b and c (see Data Release 1, version 1.2), the new year of Marion-G67 b (Data Release 3, version 1.3) and 7.7 instead of 2.1 in `other_light_sigma` of Marion-96 b.
- `../papers/`: version 2 of the paper. Its section “Changes in version 2” lists what was corrected.

No candidate of this release changed.

## Files

| File | What it holds |
|---|---|
| `../papers/marion_survey_4.pdf` | How the search was done, how each signal was tested, and what could still be wrong |
| `marion_candidates_4.csv` | The main list, one row per candidate |
| `marion_g_candidates_4.csv` | The larger candidates, with the same columns |
| `../candidates.csv` | All 227 candidates of the four releases in one table. The column `weak_in_own_pixels` marks the 13 to doubt first. |
| `next_transits_2027.csv` | The next transits of the eight candidates and of the four candidates without a number from January 1, 2027, at Earth in UTC, with uncertainties. Where the year is open, they hold only for the year in the table. |
| `single_dips_long_years.csv` | Every single dip of the six candidates with long years and of the outer planet of EPIC 211711685, with its depth and error in our own light, in EVEREST and in K2SFF |
| `years_that_remain.csv` | For planets with two dips: every possible year with its weight, with the TESS light and without it |
| `tess_at_predicted_transits.csv` | What TESS shows at the predicted transits. Its light is too noisy to tell. |
| `dates_in_between.csv` | Is a dip missing at the dates that a half, a third, … of the year would add? |
| `moments_when_other_stars_dim.csv` | For each dip of a long year: how many other stars of the campaign dim at the same moment in EVEREST |
| `moments_both_versions.csv` | For the three dips at a bad moment: how many other stars dim in EVEREST, in K2SFF and in both |
| `cosmic_ray_exposures.csv` | The five exposures that we left out of the fits because a cosmic ray had hit a pixel of the star |
| `folded_transits.csv` | The points of the figure with the folded transits |
| `second_check.csv`, `second_check_two_dips.csv` | What the second check found for each signal on its two lists. The column `planted` marks the false signals and known planets that we had mixed in as a test. |
| `third_light_version_k2sc.csv` | How each dip shows in K2SC, a version of the light that had played no part in the search |
| `signals_long_years.csv` | The repeating signals with years of more than 25 days that passed the limits of the search: 28 in the real light, 2 in the light turned upside down and 81 in the shuffled light |
| `pairs_real_light.csv`, `pairs_upside_down.csv` | Pairs of like dips in two campaigns, in the real light and in the light turned upside down |
| `clocks_from_single_dips.csv` | The 102 stars whose single dips fit a clock, most of them stars with known planets |
| `fake_planets_three_dips.csv`, `fake_planets_pairs.csv` | The fake planets that we put into the light, and whether the two searches found them |
| `reported_first_by_others.csv` | Candidates that others had seen signs of first, with links |
| `set_aside.csv` | 17 signals that failed one of our tests and may still be planets |
| `../light_curves/` | The light curve of each of the eight stars, one compressed CSV file per star. The three files that begin with `other` belong to stars of Section 8 of the paper: EPIC 211351097, EPIC 212157852 and EPIC 212563850. The outer planet of EPIC 211711685 is in the file of Marion-133. |
| `../figures/` | The figures of the paper |
| `../code/survey_4/` | The programs as they were used. The folder names inside them are those of the computers they ran on. |

## Columns of the candidate tables

| Column | Meaning |
|---|---|
| `name`, `star`, `group` | Our name, the star number in the K2 catalog (EPIC; in the table of all releases also in the TESS catalog, TIC, or the Kepler catalog, KIC), and the type of the star: red dwarf, orange dwarf (up to 5,400 K) or sun-like star |
| `ra_deg`, `dec_deg`, `position_epoch` | Position in degrees (ICRS) at the given year |
| `magnitude` | Kepler magnitude for EPIC and KIC stars, TESS magnitude for TIC stars |
| `distance_pc` | Distance in parsecs, from Gaia |
| `star_radius_sun`, `star_mass_sun`, `star_teff_k` | Star radius and mass (Sun = 1, each with an error of 4%) and temperature in kelvin, from the brightness in the K band and the distance |
| `period_d`, `t0_bjd_tdb` and their errors | Period in days, and the middle of one transit as a Barycentric Julian Date (TDB) |
| `transit_length_h`, `depth_ppm` | Length of the transit in hours, and the square of the radius ratio in parts per million, corrected for the light of neighbors. The dip itself is up to a fifth deeper, because the middle of a star is brighter than its edge. Where `grazing` is yes, it is shallower. For TESS stars, in the table of all releases, `depth_ppm` is the measured depth of the dip itself. |
| `planet_radius_earth`, `radius_err_up`, `radius_err_down` | Planet radius (Earth = 1) and its errors. Where `grazing` is yes, the radius is the middle of a wide range. |
| `light_earth` | Light that the planet gets (Earth = 1) |
| `habitable_zone` | `inside` the narrow limits, `warm edge` or empty, after Kopparapu et al. 2014, for the light in `light_earth` |
| `transits_measured` | Number of transits with usable light in the raw pixels. For TESS stars, in the list of all releases, it is the number in the light curves of the search |
| `evidence` | `strong` (five of five checks passed), `fair` (four) or `thin` (three or fewer). This release has 6, 0 and 2 of them, all four together have 52, 80 and 95. |
| `odds_false_planet`, `odds_eclipsing_pair`, `odds_planet_of_other_star` | Odds between 0 and 1 that the dip is not a planet of this star, worked out with TRICERATOPS 1.1.0. The second and third say how much of that is a pair of eclipsing stars and how much a planet of an unseen companion or background star. Noise is not included. |
| `search_score`, `own_pixel_sigma`, `other_light_sigma`, `second_check_sigma` | Strength in the search that found it (for Marion-G74 b: of the weaker dip), in our own second measurement from raw pixels, in the EVEREST light, and in the second check. For the candidates of earlier releases, their own readme files say what each number is. |

## Light curves

`time_bjd` is the full Barycentric Julian Date (TDB). `flux` is our own light curve from the raw pixels, `flux_everest` the published EVEREST light curve and `flux_k2sff` the published K2SFF light curve. All are divided by the slow changes of the star, with the dips of all its planets protected, so that 1 is normal. Each point is an average of 30 minutes, which makes short dips look a little shallower and longer. The light of close neighbors is still in.

## How it was made

Jason Peyton, an amateur astronomer, started the survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code and drafted the paper. Another instance of the same model carried out the second checks. All data come from public archives: MAST (K2 and TESS), the Gaia archive, IRSA (2MASS) and the NASA Exoplanet Archive.

## How to cite

- Paper: Peyton, J. 2026, The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once, alphaXiv, https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited
- Data: Peyton, J. 2026, Marion Survey, Data Release 4: planet candidates with long years around stars that K2 watched more than once, version 1.3, https://github.com/ogienet/marion-survey

If you find that one of these signals was reported before December 24, 2026, please write to ogiebo@gmail.com. We will credit whoever was first.
