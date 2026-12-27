# Marion Survey, Data Release 2

**66 planet candidates around 60 stars: 64 around orange and sun-like stars that the K2 mission watched, and two around red dwarfs from TESS.** None of them is confirmed.

- Author: Jason Peyton ([ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)), Marion Survey, Long Beach, California (ogiebo@gmail.com)
- Date: December 24, 2026, last corrected on December 26, 2026
- Version: 1.4
- License: Creative Commons Attribution 4.0 (CC BY 4.0). Use it for anything, and name the source.

## What to know first

1. These are **candidates**. No mass has been measured with a telescope, and no professional astronomer has reviewed the work yet.
2. A few of them are probably noise, mostly among those with thin evidence. The odds in the tables say how likely a pair of stars or an unseen companion is. They do not include noise.
3. **Added with Data Release 3:** we now ask for 6.2σ in the raw pixels instead of 5σ. Two candidates of this release lie below that and are the first to doubt: Marion-97 b and Marion-G61 b.
4. The main list, Marion-78 to Marion-116, holds 44 candidates. 37 of them have radii of 1.6 Earth radii or less, so they may be solid rock. Two more, Marion-98 b and Marion-112 b, measure about 1.5, but they may only graze their stars, so that is the middle of a wide range. The list Marion-G42 to Marion-G62 holds 22 candidates around stars where we found only larger ones.
5. Numbers go on from Data Release 1 (Marion-1 to Marion-77 and Marion-G1 to Marion-G41). A number is never changed or used again.
6. The most striking star is K2-116 (Marion-105), 163 light-years away. Three more signals there, next to its known planet, would make four planets smaller than Venus.
7. 31 more signals that we found stand on none of the usual lists, but others had reported them. They are in `reported_first_by_others.csv`, with credit.
8. **Nine of the 66 had been seen by volunteers before us**, which we learned only after we had numbered them: Marion-83 b, 84 b, 84 c, 89 b, 89 c, 111 b, 112 b, G50 b and G55 b. They keep their numbers but do not count as new. The paper names who was first. Two more are open, Marion-78 b and 81 b: others had pointed telescopes at their stars before us, so somebody may have seen their dips. They do not count as new either.

## Changes in version 1.4

- `marion_candidates_2.csv`: new notes for Marion-98 b and Marion-111 b. No measured number changed.
- `set_aside.csv`: volunteers had noted at least five of the signals before us, and one dip of a sixth.
- `reported_first_by_others.csv`: volunteers had the signals of EPIC 247384685 and EPIC 249363326 before Hidalgo Soto (2020).
- `tess_light_of_flagged_stars.csv` is new. The stars of Marion-28, 35 and 98 are on a long list of stars with dips in TESS light (Kostov et al. 2025). The table shows what we found when we looked for deep dips there. The section below explains the columns, and the program is in `../code/survey_2/6_corrections/`.
- `../papers/`: version 5 of the paper. Its section “Changes in version 5” lists what was corrected.

## Changes in version 1.3

- `reported_first_by_others.csv`: earlier finders for seven entries, and a name instead of “a volunteer” for two more.
- `marion_candidates_2.csv`: new notes for seven candidates, most of them on second stars. No measured number changed.
- `set_aside.csv`: the signal of EPIC 248604454 at 4.141 days has a number now, Marion-83 c in Data Release 4.
- `../papers/`: version 4 of the paper. Its section “Changes in version 4” lists what was corrected.

## Changes in version 1.2

- `reported_first_by_others.csv`: zoo3hans posted the signal of EPIC 248527709 at 0.903 days in 2017, before Hidalgo Soto (2020).
- `marion_candidates_2.csv`: `other_light_sigma` of Marion-96 b is 7.7, not 2.1. One error had come out four times too large.
- `../papers/`: version 3 of the paper. Its section “Changes in version 3” lists what was corrected.
- This readme: radii of grazing planets are middle values, not lower limits.

No candidate and no other number in the tables of candidates changed.

## Changes in version 1.1

- `second_check.csv`: the entry for EPIC 211730024 at 5.11482 days was labeled as a false signal. It is the known planet K2-334 b, which we had entered with a wrong transit time by mistake. That leaves 16 false signals and six known planets among the test entries, as the paper says.
- `reported_first_by_others.csv`: the signal of EPIC 249675967 at 9.95 days was first reported by Georgieva (2018), two years before Hidalgo Soto (2020), whom we had named.
- `../papers/`: version 2 of the paper, with the same credit and a check against Skydex and Zenodo.
- This readme: the author's ORCID number, and a note on the depths in `single_dips.csv`.

No candidate and no number in the tables of candidates changed.

## Files

| File | What it holds |
|---|---|
| `../papers/marion_survey_2.pdf` | How the search was done, how each signal was tested, and what could still be wrong |
| `marion_candidates_2.csv` | The main list, one row per candidate |
| `marion_g_candidates_2.csv` | The larger candidates, with the same columns |
| `next_transits_2027.csv` | The first five transits of each candidate from January 1, 2027, at Earth in UTC, with uncertainties. For most K2 stars the uncertainty is hours to days. |
| `single_dips.csv` | Every single dip that we measured, with its depth and error. For K2 stars the depth is on the scale of `depth_ppm` in the candidate tables, the square of the radius ratio. |
| `folded_transits.csv` | The points of the transit figures |
| `third_light_version_k2sc.csv` | How each dip shows in K2SC, a version of the light that had played no part in the search. It covers campaigns 3 to 8 and 10. |
| `second_check.csv` | What the second check found for each signal on its lists. The column `planted` marks the false signals and known planets that we had mixed in as a test. Marion-G55 b stands in it twice, the second time with twice its year. |
| `fake_planets_orange_dwarfs.csv`, `fake_planets_sunlike_stars.csv` | The fake planets that we put into the light of 8,000 stars each, and whether the search found them |
| `reported_first_by_others.csv` | Signals that we found too but that others had reported before, with links |
| `set_aside.csv` | Signals that failed one of our tests and may still be planets |
| `tess_light_of_flagged_stars.csv` | A search for deep dips in NASA's TESS light of three stars, Marion-28 and 35 of Data Release 1 and Marion-98 of this one |
| `../light_curves/` | The light curve of each of the 60 stars, one compressed CSV file per star |
| `../figures/` | The figures of the paper |
| `../code/survey_2/` | The programs as they were used. The folder names inside them are those of the computer they ran on. |

## Columns of the candidate tables

| Column | Meaning |
|---|---|
| `name`, `star`, `group` | Our name, the star number in the K2 (EPIC) or TESS (TIC) catalog, and the type of the star: red dwarf, orange dwarf (up to 5,400 K) or sun-like star. In the tables of fake planets, the two groups are those of the search, and the second one holds some orange dwarfs too. |
| `ra_deg`, `dec_deg`, `position_epoch` | Position in degrees (ICRS) at the given year |
| `magnitude` | Kepler magnitude for EPIC stars, TESS magnitude for TIC stars |
| `distance_pc` | Distance in parsecs, from Gaia |
| `star_radius_sun`, `star_mass_sun`, `star_teff_k` | Star radius and mass (Sun = 1, each with an error of 4%) and temperature in kelvin, from the brightness in the K band and the distance |
| `period_d`, `t0_bjd_tdb` and their errors | Period in days, and the middle of one transit as a Barycentric Julian Date (TDB) |
| `transit_length_h`, `depth_ppm` | Length of the transit in hours, and the square of the radius ratio in parts per million, corrected for the light of neighbors. For TESS stars it is the measured depth of the dip. |
| `planet_radius_earth`, `radius_err_up`, `radius_err_down` | Planet radius (Earth = 1) and its errors. Where `grazing` is yes, the planet may only graze the edge of its star, and the radius is the middle of a wide range: the planet could be much larger, and also somewhat smaller, as the errors say. |
| `light_earth` | Light that the planet gets (Earth = 1) |
| `habitable_zone` | `inside`, `warm edge` or empty, after Kopparapu et al. 2014. It is empty for all candidates of this release. |
| `transits_measured` | Number of transits with usable light: for K2 stars in the raw pixels (`single_dips.csv` lists them one by one), for the two TESS stars in the light curves of the search |
| `evidence` | `strong` (five of five checks passed), `fair` (four) or `thin` (three or fewer). This release has 10, 20 and 36 of them. |
| `odds_false_planet`, `odds_eclipsing_pair`, `odds_planet_of_other_star` | Odds between 0 and 1 that the dip is not a planet of this star, worked out with TRICERATOPS 1.1.0. The second and third say how much of that is a pair of eclipsing stars and how much a planet of an unseen companion or background star. Noise is not included. |
| `search_score`, `own_pixel_sigma`, `other_light_sigma`, `second_check_sigma` | Strength in the search, in our own second measurement from raw pixels, in another team's light curve (EVEREST for K2 stars, NASA's TESS-SPOC light for the two TESS stars, where we had searched our own), and in the second check |

## Columns of `tess_light_of_flagged_stars.csv`

Each sector of TESS light was searched on its own, in medians over half an hour. There are three rows for each sector, one for each depth of the fake dips.

| Column | Meaning |
|---|---|
| `candidate`, `star`, `sector` | Our name, the star number in the TESS catalog and the sector |
| `half_hours`, `scatter_ppm` | Number of half hours with light, and how much they scatter, in parts per million |
| `strongest_repeating_dip_sigma`, `its_period_d` | The strongest dip that repeats, for periods from 0.3 days to half the sector. The period is another one in every sector, so we take these dips for noise. |
| `best_dip_at_our_period_sigma`, `best_dip_at_our_period_percent` | The strongest dip at the period of our candidate, for any start time |
| `fake_dip_percent`, `fakes_per_period` | Depth of the fake dips of 1.5 hours that we put into the light, and how many we tried at each period |
| `found_at_1_d` to `found_at_8_d` | How many of them came out stronger than anything in the real light, at periods of 1, 2, 4 and 8 days |

## Light curves

- **K2 stars:** `time_bjd` is the full Barycentric Julian Date (TDB). `flux` is our own light curve from the raw pixels, and `flux_everest` is the published EVEREST light curve, both cleaned in the same way and divided by the slow changes of the star, so that 1 is normal. Each point is an average of 30 minutes, which makes short dips look a little shallower and longer. The light of close neighbors is still in. **For K2-116 (EPIC 206119924) use `flux_everest`.** The image of this bright star overflows, and our own light loses most of its dips, those of the known planet too.
- **TESS stars:** `time_btjd` is the Barycentric Julian Date minus 2,457,000. We made these light curves from the full-frame images. The light of neighboring stars has been allowed for.

## How it was made

Jason Peyton, an amateur astronomer, started the survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code and drafted the paper. Another instance of the same model carried out the second checks. All data come from public archives: MAST (K2 and TESS), the Gaia archive, IRSA (2MASS) and the NASA Exoplanet Archive.

## How to cite

- Paper: Peyton, J. 2026, The Marion Survey II: planet candidates around orange and sun-like stars watched by K2, alphaXiv, https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2
- Data: Peyton, J. 2026, Marion Survey, Data Release 2: planet candidates around orange and sun-like stars, version 1.4.

If you find that one of these signals was reported before December 24, 2026, please write to ogiebo@gmail.com. We will credit whoever was first.
