# Marion Survey, Data Release 3

**27 planet candidates around 27 stars that the K2 mission watched, with a test of what noise looks like and a search for planets with long years.** None of the candidates is confirmed.

- Author: Jason Peyton ([ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)), Marion Survey, Long Beach, California (ogiebo@gmail.com)
- Date: December 24, 2026, last corrected on December 26, 2026
- Version: 1.5
- License: Creative Commons Attribution 4.0 (CC BY 4.0). Use it for anything, and name the source.

## What to know first

1. These are **candidates**. No mass has been measured with a telescope, and no professional astronomer has reviewed the work yet.
2. The main list, Marion-117 to Marion-132, holds 16 candidates. 15 of them have radii of 1.6 Earth radii or less, so they may be solid rock. The list Marion-G63 to Marion-G73 holds 11 larger ones, which are probably wrapped in gas.
3. **Five candidates rest on only two transits** (Marion-G63 to Marion-G66 and Marion-G68). Their years are right only if one planet makes both dips. Marion-G67 b rests on three, one of them in light from before the telescope pointed steadily.
4. We expect about one of the 21 faint red dwarf signals on the lists to be noise. The limit of 6.2σ was set after we had measured the signals, so it could be a few more. The odds in the tables do not include noise.
5. Numbers go on from Data Release 2 (Marion-116 and Marion-G62). A number is never changed or used again.
6. Four more signals that we found had been reported by others. They are in `reported_first_by_others.csv`, with credit. **Two of the 27 had been seen before as well**, by the volunteer Vidar87 in 2017: Marion-128 b and Marion-G69 b. They keep their numbers but do not count as new.
7. **For Data Releases 1 and 2:** the noise test in this release shows that our old limit of 5σ in the raw pixels was too low for red dwarfs. Thirteen K2 candidates of the first two releases lie below the new limit of 6.2σ: Marion-46 b, 49 b, 59 b, 67 b, 68 c, 69 c, 73 b, 76 b, 97 b, and Marion-G29 c, G33 b, G41 b and G61 b. All carry thin evidence already. Doubt these first.

## Changes in version 1.5

- `set_aside.csv`: the volunteer ajamyajax had called EPIC 234541521 a possible pair of stars in 2017.
- `../papers/`: version 5 of the paper. The volunteer Dolorous_Edd had the right year of K2-251 b and the dips of EPIC 236344753 in 2017, and the paper says so now. Its section “Changes in version 5” lists what was corrected.

No candidate and no number changed.

## Changes in version 1.4

- `marion_candidates_3.csv`: a new note for Marion-124 b, on two neighbors that could be the source of its dips.
- `../candidates.csv`: the new notes of Data Releases 1 to 3. No measured number changed.
- `reported_first_by_others.csv`: the year that zoo3hans gave for EPIC 245989879 is 33.55 days.
- `../papers/`: version 4 of the paper, with a title that says “candidates”. Its section “Changes in version 4” lists what was corrected.

## Changes in version 1.3

- **Marion-G67 b:** a third dip, on March 12, 2014, makes its year 18.670 days instead of 18.653. The candidate tables, `single_dips.csv` and `next_transits_2027.csv` have the new values. The third dip lies in light from before the telescope pointed steadily. `marion_g67_march_2014.csv` holds that light, and `../code/survey_3/7_corrections/third_dip_of_marion_g67b.py` measures it.
- `../candidates.csv`: the new sizes of Marion-1 b and c (see Data Release 1, version 1.2), and 7.7 instead of 2.1 in `other_light_sigma` of Marion-96 b.
- `../papers/`: version 3 of the paper. Its section “Changes in version 3” lists what was corrected.
- This readme: radii of grazing planets are middle values, not lower limits.

No other candidate of this release changed.

## Changes in version 1.2

- This readme only. The table of all three releases also holds 55 candidates of TESS stars. For them `depth_ppm` is the measured depth of the dip and `magnitude` the TESS magnitude. Version 1.1 explained both columns for K2 stars only.

No table, figure or paper changed.

## Changes in version 1.1

- `../papers/`: version 2 of the paper. It corrects four statements of version 1. Its section “Changes in version 2” lists them.
- `shared_clocks_13_candidates.csv` and `../code/survey_3/6_notebook_steps/shared_clocks_of_13_candidates.py` are new. They hold a test of 13 candidates that the list of Dattilo et al. (2019) could not cover.
- This readme: the author's ORCID number, and notes on what the depths mean.

No candidate and no number in the other tables changed.

## Files

| File | What it holds |
|---|---|
| `../papers/marion_survey_3.pdf` | How the search was done, how each signal was tested, and what could still be wrong |
| `marion_candidates_3.csv` | The main list, one row per candidate |
| `marion_g_candidates_3.csv` | The larger candidates, with the same columns |
| `../candidates.csv` | All 219 candidates of the three releases in one table. The column `weak_in_own_pixels` marks the 13 to doubt first. |
| `next_transits_2027.csv` | The first five transits of each candidate from January 1, 2027, at Earth in UTC, with uncertainties. For most stars the uncertainty is hours to days. |
| `single_dips.csv` | Every single dip that we measured, with its depth and error. For K2 stars the depth is on the scale of `depth_ppm` in the candidate tables, the square of the radius ratio. |
| `folded_transits.csv` | The points of the transit figure |
| `second_check.csv`, `second_check_two_dips.csv` | What the second check found for each signal on its lists. The column `planted` marks the false signals and known planets that we had mixed in as a test. |
| `marion_g67_march_2014.csv` | The light of Marion-G67 from March 12 to 15, 2014, with the third dip: our own, with the motion of the star taken out by its own pixels, and EVEREST |
| `third_light_version_k2sc.csv` | How each dip shows in K2SC, a version of the light that had played no part in the search |
| `noise_test.csv` | 78 signals that the search had found in light turned upside down, measured in the raw pixels like real ones |
| `faint_signals.csv` | The 62 faint signals of red dwarfs, with their strength in the raw pixels. Those that became candidates have a name. |
| `pairs_real_light.csv`, `pairs_upside_down.csv` | All pairs of single dips, in the real light and in the light turned upside down |
| `pairs_measured_in_raw_pixels.csv` | The 73 pairs that stood on none of our lists of known planets and candidates, measured in the raw pixels |
| `dates_in_between.csv` | For each star with two dips: is a dip missing at a half, a third, … of the time between them? |
| `fake_planets_long_years.csv` | The 19,787 fake planets with years of 18 to 75 days that we put into the light, and whether the search found them |
| `reported_first_by_others.csv` | Signals that we found too but that others had reported before, with links |
| `shared_clocks_13_candidates.csv` | For the 13 K2 candidates of all three releases that were seen only in campaigns 0, 11, 17 and 18: how many other stars of the same campaign dip on the same clock, or on half, twice or three times its period, and how many do so at 60 random start times |
| `set_aside.csv` | Signals that failed one of our tests and may still be planets |
| `../light_curves/` | The light curve of each of the 27 stars, one compressed CSV file per star. The three files that begin with `other` belong to stars that the paper describes but that are not on our lists: EPIC 236344753 (the bright double star), EPIC 228758778 (K2-251) and EPIC 247832255. |
| `../figures/` | The figures of the paper |
| `../code/survey_3/` | The programs as they were used. The folder names inside them are those of the computer they ran on. |

## Columns of the candidate tables

| Column | Meaning |
|---|---|
| `name`, `star`, `group` | Our name, the star number in the K2 catalog (EPIC; in the table of all three releases also in the TESS catalog, TIC, or the Kepler catalog, KIC), and the type of the star: red dwarf, orange dwarf (up to 5,400 K) or sun-like star |
| `ra_deg`, `dec_deg`, `position_epoch` | Position in degrees (ICRS) at the given year |
| `magnitude` | Kepler magnitude for EPIC and KIC stars, TESS magnitude for TIC stars |
| `distance_pc` | Distance in parsecs, from Gaia |
| `star_radius_sun`, `star_mass_sun`, `star_teff_k` | Star radius and mass (Sun = 1, each with an error of 4%) and temperature in kelvin, from the brightness in the K band and the distance |
| `period_d`, `t0_bjd_tdb` and their errors | Period in days, and the middle of one transit as a Barycentric Julian Date (TDB) |
| `transit_length_h`, `depth_ppm` | Length of the transit in hours, and the square of the radius ratio in parts per million, corrected for the light of neighbors. The dip itself is up to a fifth deeper, because the middle of a star is brighter than its edge. Where `grazing` is yes, it is shallower. **For TESS stars**, in the table of all three releases, `depth_ppm` is the measured depth of the dip itself. |
| `planet_radius_earth`, `radius_err_up`, `radius_err_down` | Planet radius (Earth = 1) and its errors. Where `grazing` is yes, the planet may only graze the edge of its star, and the radius is the middle of a wide range: the planet could be much larger, and also somewhat smaller, as the errors say. |
| `light_earth` | Light that the planet gets (Earth = 1) |
| `habitable_zone` | `inside`, `warm edge` or empty, after Kopparapu et al. 2014 |
| `transits_measured` | Number of transits with usable light in the raw pixels (`single_dips.csv` lists them one by one). For TESS stars, in the list of all three releases, it is the number in the light curves of the search |
| `evidence` | `strong` (five of five checks passed), `fair` (four) or `thin` (three or fewer). This release has 1, 15 and 11 of them, all three together have 46, 80 and 93. |
| `odds_false_planet`, `odds_eclipsing_pair`, `odds_planet_of_other_star` | Odds between 0 and 1 that the dip is not a planet of this star, worked out with TRICERATOPS 1.1.0. The second and third say how much of that is a pair of eclipsing stars and how much a planet of an unseen companion or background star. Noise is not included. |
| `search_score`, `own_pixel_sigma`, `other_light_sigma`, `second_check_sigma` | Strength in the search (for stars with two dips: the strength of the weaker dip), in our own second measurement from raw pixels, in the EVEREST light, and in the second check. For the candidates of the first two releases, their own readme files say what each number is. |

## Light curves

`time_bjd` is the full Barycentric Julian Date (TDB). `flux` is our own light curve from the raw pixels, `flux_everest` the published EVEREST light curve and `flux_k2sff` the published K2SFF light curve. Only the files of EPIC 236344753 and EPIC 228758778 hold `flux_k2sff`, and those two have no `flux`. All are cleaned in the same way and divided by the slow changes of the star, so that 1 is normal. Each point is an average of 30 minutes, which makes short dips look a little shallower and longer. The light of close neighbors is still in.

## How it was made

Jason Peyton, an amateur astronomer, started the survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code and drafted the paper. Another instance of the same model carried out the second checks. All data come from public archives: MAST (K2 and TESS), the Gaia archive, IRSA (2MASS) and the NASA Exoplanet Archive.

## How to cite

- Paper: Peyton, J. 2026, The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2, alphaXiv, https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2
- Data: Peyton, J. 2026, Marion Survey, Data Release 3: faint planet candidates of red dwarfs and candidates with long years in the light of K2, version 1.5.

If you find that one of these signals was reported before December 24, 2026, please write to ogiebo@gmail.com. We will credit whoever was first.
