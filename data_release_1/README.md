# Marion Survey, Data Release 1

**126 planet candidates around 113 red dwarfs, found in public light from TESS, K2 and Kepler.** None of them is confirmed.

- Author: Jason Peyton ([ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)), Marion Survey, Long Beach, California (ogiebo@gmail.com)
- Date: December 24, 2026, last corrected on December 26, 2026
- Version: 1.4
- License: Creative Commons Attribution 4.0 (CC BY 4.0). Use it for anything, and name the source.

## What to know first

1. These are **candidates**. No mass has been measured with a telescope, and no professional astronomer has reviewed the work yet.
2. Our guess is that noise accounts for about one in ten, mostly among those with thin evidence. By our odds, pairs of eclipsing stars add about two more, and about one planet in ten may circle an unseen companion of its star and be larger than listed.
3. **Added with Data Release 3:** a later noise test showed that 5σ in the raw K2 pixels is not a safe limit for red dwarfs. We now ask for 6.2σ. Eleven K2 candidates of this release lie below that and are the first to doubt: Marion-46 b, 49 b, 59 b, 67 b, 68 c, 69 c, 73 b, 76 b, G29 c, G33 b and G41 b.
4. The main list, Marion-1 to Marion-77, holds 84 candidates. 62 of them have radii of 1.6 Earth radii or less, so they may be solid rock. For one of these, Marion-62 b, the radius is the middle of a wide range, because the planet may only graze its star. The list Marion-G1 to Marion-G41 holds 42 candidates that are probably too large for that.
5. A number is never changed or used again. Marion-10 b, 11, 50, 52, 75 and G21 are missing because others had listed those signals first. They are in `reported_first_by_others.csv`, with credit.
6. **Nine of the 126 had been seen by others before us**, which we learned only after we had numbered them: Marion-10 c, 56 b, 57 b, 72 b, G10 b, G11 b, G12 b, G14 b and G38 b. They keep their numbers but do not count as new. The paper names who was first. Marion-22 b is open: a large telescope had looked at its star before us, so somebody may have seen its dips. It does not count as new either.

## Changes in version 1.4

- `marion_candidates.csv`: new notes for six candidates. This list ends at 1.85 Earth radii. In the smaller circle of the pixel test Marion-19 b, 25 b and 43 b would be larger than that, and in the wider one Marion-32 b would, but none of them in both. (Marion-37 b would in both, but its star is too restless for this test.) The stars of Marion-28 and 35 are on the list of Kostov et al. (2025) of stars with dips. No measured number changed.
- `open_signals.csv`: volunteers had posted EPIC 211407435 and EPIC 215819745 before us. EPIC 235125598 is open, because others had looked at its star with telescopes.
- `reported_first_by_others.csv`: zoo3hans was the first with the signal of EPIC 246851148. The credit to a second finder belonged to another signal of that star.
- `../data_release_2/tess_light_of_flagged_stars.csv` is new. It holds our search for deep dips in NASA's light of Marion-28 and 35. We found none that repeat.
- `../papers/`: version 4 of the paper. Its section “Changes in version 4” lists what was corrected.

## Changes in version 1.3

- `pixel_test_tess.csv` is new. It holds a new measurement of 53 TESS candidates from the pixels, made to see which star dims and whether the light of neighbors spoils the sizes. They hold as a group. The section below explains the columns.
- `marion_candidates.csv` and `marion_g_candidates.csv`: new notes for 21 candidates, most of them on second stars. No measured number changed.
- `reported_first_by_others.csv`: earlier finders for seven entries.
- `open_signals.csv`: EPIC 202137680 has a number now, Marion-G67 b in Data Release 3.
- For Marion-1 b and c, `single_dips.csv` and `folded_transits.csv` still hold the light of our first analysis, in which the dips look too shallow (about 0.19% and 0.27%). The corrected depths are in `marion_candidates.csv`. The errors in `next_transits_2027.csv` are those of version 1 of the paper and too small for the summer of 2027.
- `../papers/`: version 3 of the paper. Its section “Changes in version 3” lists what was corrected.

## Changes in version 1.2

- `marion_candidates.csv`: new depths, sizes and notes for Marion-1 b (1.56 instead of 1.33 Earth radii) and Marion-1 c (1.75 instead of 1.56). A second analysis took off more of the light of a neighbor star. The dips are 0.28% to 0.34% deep for b and 0.32% to 0.45% for c, depending on the method, and the table gives the middle. The odds in the table were worked out with the old depths.
- `marion_1_forecast_2027.csv` still holds the forecast of version 1 of the paper. Its ranges are too narrow. Version 2 of the paper has the new one.
- `../papers/`: version 2 of the paper. Its section “Changes in version 2” lists what was corrected.
- This readme: radii of grazing planets are middle values, not lower limits.

## Changes in version 1.1

Only this readme changed: the author's ORCID number, and a note on the depths in `single_dips.csv`.

## Files

| File | What it holds |
|---|---|
| `../papers/marion_survey_1.pdf` | How the search was done, how each signal was tested, and what could still be wrong |
| `marion_candidates.csv` | The main list, one row per candidate |
| `marion_g_candidates.csv` | The larger candidates, with the same columns |
| `next_transits_2027.csv` | The first five transits of each candidate from January 1, 2027, at Earth in UTC, with uncertainties |
| `single_dips.csv` | Every single dip that we measured, with its depth and error. For K2 stars the depth is on the scale of `depth_ppm` in the candidate tables, the square of the radius ratio. |
| `folded_transits.csv` | The points of the transit figures |
| `second_check.csv` | What the second check found for each signal. Rows with `planted` = yes are false signals that we hid in the later lists as a test. |
| `pixel_test_tess.csv` | The new measurement of 53 TESS candidates from the pixels (Section 8 of the paper) |
| `tess_look_at_k2_finds.csv` | What TESS shows at the times that the K2 finds of the first round predict |
| `marion_1_shifts.csv` | How early or late the transits of Marion-1 b and c ran in each TESS sector (Table 8 of the paper) |
| `marion_1_forecast_2027.csv` | How early or late they should run in 2027 if the two planets pull on each other: the forecast of version 1 of the paper, with ranges that are too narrow |
| `reported_first_by_others.csv` | Signals that we found too but that others had reported before, with links |
| `open_signals.csv` | Signals that failed one of our rules and may still be planets |
| `../light_curves/` | The light curve of each of the 113 stars, one compressed CSV file per star |
| `../figures/` | The figures of the paper |
| `../code/survey_1/` | The programs as they were used. The folder names inside them are those of the computer they ran on. |

## Columns of the candidate tables

| Column | Meaning |
|---|---|
| `name`, `star` | Our name, and the star number in the TESS (TIC), K2 (EPIC) or Kepler (KIC) catalog |
| `ra_deg`, `dec_deg`, `position_epoch` | Position in degrees (ICRS) at the given year |
| `magnitude` | TESS magnitude for TIC stars, Kepler magnitude for the others |
| `distance_pc` | Distance in parsecs, from Gaia |
| `star_radius_sun`, `star_mass_sun`, `star_teff_k` | Star radius and mass (Sun = 1, each with an error of 4%) and temperature in kelvin |
| `period_d`, `t0_bjd_tdb` and their errors | Period in days, and the middle of one transit as a Barycentric Julian Date (TDB) |
| `transit_length_h`, `depth_ppm` | Length of the transit in hours, and its depth in parts per million, corrected for the light of neighbors. For TESS stars this is the measured depth of the dip, for K2 and Kepler stars the square of the radius ratio. |
| `planet_radius_earth`, `radius_err_up`, `radius_err_down` | Planet radius (Earth = 1) and its errors. Where `grazing` is yes, the planet may only graze the edge of its star, and the radius is the middle of a wide range: the planet could be much larger, and also somewhat smaller, as the errors say. |
| `light_earth`, `light_earth_second_estimate` | Light that the planet gets (Earth = 1), and a second estimate from the star's brightness in the K band |
| `habitable_zone` | `inside`, `warm edge` or empty, after Kopparapu et al. 2014 |
| `transits_measured` | Number of transits with usable light: for TESS stars in the light curves of the search, for K2 and Kepler stars in the raw pixels (`single_dips.csv` lists those one by one) |
| `evidence` | `strong` (five of five checks passed), `fair` (four) or `thin` (three or fewer). This release has 35, 45 and 46 of them. The paper names the grades that we lowered by hand. |
| `odds_false_planet`, `odds_eclipsing_pair`, `odds_planet_of_other_star` | Odds between 0 and 1 that the dip is not a planet of this star, worked out with TRICERATOPS 1.1.0. The second and third say how much of that is a pair of eclipsing stars and how much a planet of an unseen companion or background star. Noise is not included. |
| `search_score`, `own_pixel_sigma`, `other_light_sigma`, `second_check_sigma` | Strength in the search, in our own second measurement from raw pixels, in another team's light curve, and in the second check. For K2 stars the third is the stronger of EVEREST and K2SFF. For TESS stars it is the strongest of SPOC, TESS-SPOC and QLP, but without TESS-SPOC where that light was part of our search. It is empty where no such light exists. |

## Columns of `pixel_test_tess.csv`

| Column | Meaning |
|---|---|
| `sectors` | Number of TESS sectors used |
| `depth_in_search_light_ppm` | Mean depth of the dips in the light curve of the search, over the full transit length |
| `depth_in_pixels_ppm`, `error_ppm` | The same from the pixels, in a circle of 1.1 pixels: lost light divided by the light that the star alone should give |
| `depth_wider_aperture_ppm`, `error_wider_ppm` | The same in a circle of 1.6 pixels |
| `ratio`, `ratio_error` | New depth divided by the depth in the light of the search |
| `odd_minus_even_sigma` | Difference between odd and even dips in the pixels, in units of its error |
| `best_place_east_arcsec`, `best_place_north_arcsec` and errors | Where the lost light lies, counted from the star |
| `signal_at_star_sigma`, `chi2_behind_best_place` | Strength of the signal when it is placed on the star, and how much worse that fits than the best place |
| `next_star_arcsec`, `next_star_tmag` | The other Gaia star that fits best as the source: its distance and TESS magnitude |
| `next_star_would_lose_percent` | How much light that star would have to lose |
| `next_star_chi2_behind_star` | How much worse it fits than our star. Negative means better. Below about 6, TESS cannot tell the two apart. |
| `gaia_points`, `gaia_result` | Gaia's own measurements that happened during a dip, for stars where we looked |

## Light curves

- **TESS stars:** `time_btjd` is the Barycentric Julian Date minus 2,457,000. `flux` is the star's light divided by its slow changes, so that 1 is normal. Points are averages of 10 minutes, or 30 minutes in the first two years. The light of neighboring stars has been allowed for, so the dips have about the depth given in `depth_ppm`. In the first TESS part of the search, the points of sectors 1 to 86 come from NASA's TESS-SPOC light curves for the stars that have them. All others we measured ourselves in the full-frame images.
- **K2 stars:** `time_bjd` is the full Barycentric Julian Date (TDB). `flux` is our own light curve from the raw pixels, and `flux_everest` is the published EVEREST light curve, both cleaned in the same way. Each point is an average of 30 minutes, which makes short dips look a little shallower and longer. For close pairs of stars the light of the second star is still in, so there the dips are shallower than `depth_ppm`. The same holds for grazing transits, in which the planet covers only the edge of the star.
- **Kepler star (Marion-G31):** the published light curve of the quarter with the dips, with `time_bjd` as for K2.

## How it was made

Jason Peyton, an amateur astronomer, started the survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code and drafted the paper. Separate instances of the same model carried out the second checks. All data come from public archives: MAST (TESS, K2, Kepler), the Gaia archive, IRSA (ZTF, 2MASS) and the NASA Exoplanet Archive.

## How to cite

- Paper: Peyton, J. 2026, The Marion Survey: rocky planet candidates around red dwarfs, alphaXiv, https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates
- Data: Peyton, J. 2026, Marion Survey, Data Release 1: planet candidates around red dwarfs, version 1.4.

If you find that one of these signals was reported before December 24, 2026, please write to ogiebo@gmail.com. We will credit whoever was first.
