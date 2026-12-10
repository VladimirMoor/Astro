# ExoPlanets: large transit timing anomalies

Search for transiting planets and candidates whose transit times drift by hours to days
(far beyond typical TTVs). Project plan: [exoplanet-ttv-brief.md](exoplanet-ttv-brief.md).
Terms and abbreviations: [GLOSSARY.md](GLOSSARY.md).

## Setup

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

`setuptools` is listed because `batman` still imports `distutils`, which is gone from Python 3.12+.

## Usage

Measure every transit of a KOI and build its O-C diagram:

```bash
.venv/bin/python scripts/measure_oc.py K00142.01
```

Day-scale positive control (circumbinary planet, not a KOI):

```bash
.venv/bin/python scripts/control_kepler413.py
```

Outputs go to `results/<name>/`: `transit_times.csv`, `summary.json`, `oc.png`.
Downloaded light curves are cached in `data/` (not in git).

Synthetic injection-recovery checks:

```bash
.venv/bin/python tests/test_timing.py
```

## How timing works

- `ttv/lightcurve.py`: Kepler PDCSAP quarters, normalised and stitched; sigma-clipped
  Savitzky-Golay flattening, used only for the noise level, flares and plots (without a
  transit mask it removes up to half the depth of a shallow transit); masking of data next
  to gaps (thermal ramps).
- `ttv/eclipses.py`: masking eclipses of a binary host.
- `ttv/model.py`: batman transit template integrated over the 29.4 min exposure;
  can be stretched in time to try other durations.
- `ttv/timing.py`, per transit:
  1. coarse search over a window of +-P/2 around the predicted time, so the windows tile
     the light curve and shifts of hours or days are found, not lost: at every trial time
     a local quadratic baseline minus depth x template (free depth, several durations) is
     fitted to the raw flux;
  2. fine fit of the same model on a fine grid; error from Delta chi^2 = 1, inflated by
     the reduced chi^2;
  3. checks, giving a `flag` per epoch:
     - `weak`: below Delta chi^2 = 25, or not 1.5x above the best bump (instead of a dip)
       in the same window (look-elsewhere control for wide windows);
     - `step`: a drop with exponential recovery (Kepler sensitivity dropout) fits nearly
       as well as a transit;
     - `edge`, `low_coverage`, `no_data`.
- `ttv/oc.py`: weighted linear ephemeris and O-C.
- `scripts/measure_oc.py: flag_displaced`: a transit far from its neighbours is `gap_alias`
  (no data where it should be), `second_event` (a dip there too: two events in the window,
  e.g. both eclipses of a binary) or `displaced` (data without a dip where it should be:
  a real shift, the target of the project).

Times are BKJD = BJD_TDB - 2454833 throughout.

## Status

| Control | Result |
|---|---|
| Kepler-88 b (hour-scale TTV) | 116 transits, O-C half-amplitude 12.2 h (published ~12 h), median error 2.3 min; per transit against Holczer et al. 2016: all 116 matched, mean offset -0.07 min, scatter 1.4 min |
| Kepler-413 b (day-scale, circumbinary) | 7 of 8 published transits located, 4 above threshold, 0 false alarms; timing within 0.4-1.0 sigma of Kostov et al. 2014; O-C spans -18...+38 h; one real transit sits exactly on the `step` threshold |
| Synthetic, +-0.5 d shifts | all recovered with a +-P/2 window; a +-2 h window keeps only 12 of 69 |

| Sample 1: 202 KOI false positives "not transit-like" | no day-scale anomaly survives the checks; 134 too faint for per-transit timing; one eclipsing binary (K06976.01) with a step-like ETV of ~2.8 h, which is the known triple of Borkovits et al. 2016, at its outer periastron. [Report](results/fp_nt_only/REPORT.md) |

| Sample 1, group timing of the 135 faint KOIs | 6 timed, none with an O-C beyond the transit duration; the rest are below the method's limit (total S/N ~25). Injections into 20 real light curves: 0 false large shifts; a +0.6 d step is found in 15/20 at S/N 40. [Report](results/fp_nt_only/REPORT.md#слабые-объекты-хронометраж-по-группам-транзитов) |

| Sample 2: 205 shallow (<= 3%) KOI false positives "stellar eclipse" | no day-scale anomaly; 25 eclipsing binaries with timing variations: all 11 strong ones are known triples (Borkovits et al. 2016), K00190.01 (outer orbit ~270 d, ~5 min; third star seen by SOPHIE, orbit unpublished) and K06017.01 (companion with P3 > ~4-6 yr: same curvature in secondary eclipses, turnover confirmed with TESS) are in no triple catalogue. [Report](results/fp_ss_shallow/REPORT.md) |

| Sample 3: 136 KOIs whose transits Holczer et al. 2016 flagged, lost or timed at the window edge (`scripts/select_holczer.py`) | no new day-scale shifts; every `ttv`/`large`/`extreme` object is a known TTV system. Kepler-603 b (K00564.01) drifts 2.5 d off the NASA Exoplanet Archive ephemeris by the end of Kepler (archive `ttv_flag = 0`); stacked at its measured times it is 4.3 +- 0.4 R_Earth (archive 2.65), and c shows an O-C arc with the same super-period. An N-body fit (TTVFast; MCMC; REBOUND stability) prefers an unseen 1.2 +- 0.2 M_Jup planet at 62.82 d near 3:1 with b and 2:1 with c (RV 57 +- 9 m/s); chaotic but intact over 5.8 Myr with a realistic mass of b; c transits forecast 1-2 d after the catalogue ephemeris, +-1.2 d ([analysis](results/kepler603/REPORT.md)). Fixed the `step` rule, which rejected most transits at S/N ~ 8 (Kepler-30 b was `sporadic`, now `extreme`); samples 1 and 2 rerun, conclusions unchanged. Two candidates with smooth O-C arcs of tens of hours from unseen perturbers: K01884.01 (DR25 score 0.011, `LPP_DV`: folded on the catalogue ephemeris its transit looks V-shaped, 990 ppm; stacked at the measured times it is a flat-bottomed 2490 ppm, 4.5 R_Earth transit) and K01145.01. Their catalogue ephemerides are already 23-29 h off within Kepler and 5-9 d off by 2027; N-body fits (`scripts/ttv_nbody.py`, `ttv/nbody.py`) leave the perturber non-unique (5 M_Earth to several M_Jup), but a three-planet fit of KOI-1884 (with the inner candidate .02 timed in groups) leaves only X at ~47 d or 68-70 d and puts the 2027 transits of .01 in a ~0.6 d window, 5 d before the catalogue ephemeris ([analysis](results/nbody/REPORT.md)). [Report](results/holczer_flagged/REPORT.md) |

| Stage 5: 168 KOIs (period > 3 d, TESS S/N >= 10) timed in TESS by season (`scripts/tess_sample.py`; one common offset per season over +-P/2) | 88 of 138 detected; no day-scale shift. Kepler-74 b (K00200.01, confirmed hot Jupiter) arrives 0.35-0.83 h early and earlier each season (2021-2024), confirmed by an independent fold (`scripts/tess_fold_check.py`); a parabola fitted to the Kepler times alone (5 sigma curvature) predicts all four seasons within 1 sigma (`scripts/oc_extrapolate.py`): dP/dt = -617 +- 36 ms/yr, not tidal, so a light-travel-time acceleration of 0.29 km/s/yr or apsidal precession; Kaye & Aigrain 2025 list it as linear. Holczer's independent times give the same curvature; no spot correlation, no shape change; the published RVs prefer a trend of -200 m/s/yr (-350...-50), consistent with light travel time around an unseen companion (circular orbit: >= 0.18 M_sun, P3 >= ~20 yr); apsidal precession is excluded by the constant Kepler duration and the RVs. Gaia DR4 epoch astrometry (Dec 2026) sees no acceleration (< 0.11 km/s/yr on the sky, 95%): the companion survives only within 21 deg of the line of sight (7% of orientations), so the light-travel-time reading is now in tension ([check](results/novelty_dr4/REPORT.md)). The 2 June 2027 transit is due 18:17-18:39 UTC, 0.7-1.1 h before the linear ephemeris ([analysis](results/kepler74/REPORT.md), `scripts/kepler74_analysis.py`). Curvature scan of all 87 TESS-detected KOIs (`scripts/curvature_scan.py`): 6 prefer a parabola; besides Kepler-74 b and the two EBs, Kepler-1658 b gives dP/dt = -125 +- 22 ms/yr (published -131), Kepler-450 b's late TESS transits fix its known TTV period at 1800 +- 80 d (not ~1000 d), one false alarm. EBs K00080.01 (eclipses 2.1-3.6 h early, also predicted by the Kepler parabola: third body) and K00185.01 (0.8 h early, periodic). Control Kepler-1658 b: 11-19 min early, as published. Fixed: memory blow-up of `local_terms` on 2-min data (froze the machine), junk TESS cadences (`spike_mask`), single-transit seasons no longer count as shifts. [Report](results/tess_followup/REPORT.md) |

| Stage 3: single transit-like events without a period (`ttv/single_events.py`: matched filter over the whole light curve, 1.5-24 h, red noise per 30-d block; one-point, step and coverage checks) linked into chains with a variable period (`ttv/chains.py`, +-10% per spacing, skipped epochs checked against the filter), eclipses of a binary host masked from the Villanova catalogue centred on the data (`scripts/single_events.py`) | Blind control on 10 Kepler circumbinary planets: 8 found at their periods (Kepler-16, 34, 35, 38, 47 c, 64, 453, 1661), with O-C up to 66 h; missed: Kepler-413 (transits stop for 2.5 yr) and Kepler-1647 (1108 d, < 3 transits). ~10 s and < 1 GB per star. 788 detached Villanova EBs (morph < 0.5, P 3-100 d, Kp < 15.5): no new planet with drifting transits; chains vetted by period ratio, eclipse phase, mask edge, phase concentration and noise (`scripts/vet_chains.py`), a shuffle false-alarm test (`scripts/chain_fap.py`) and by eye (`scripts/chain_zoom.py`); the only significant variable-period chain is the known triple KIC 11495766 (120.7-d eclipses, Zhang et al. 2018), found blind. 50 half-day intervals of spacecraft systematics hold 13.5% of all events (BKJD 1093.77: a dip in 99 stars); `scripts/common_mode.py` lists them in `results/single_events/kepler_common_mode.csv`, and `--veto` keeps events there (S/N < 50) out of chains. Light curves now come straight from the archive directory with timeouts (the MAST API hung for hours). 3000 quiet dwarfs without a KOI (`samples/nokoi_quiet.csv`, lowest CDPP in DR25): no drifting or missed periodic planet; the single-eclipse KIC 3346436 (15%, BKJD 996.33; Kawahara & Masuda 2019) found blind. Quiet stars show 167 more intervals of spacecraft systematics (205 in all, 7% of the mission). New chain checks: rolling-band flags (`ttv.lightcurve.load_quality`; a chain fails when half its events or more sit on flagged days) and season/CCD-channel concentration; they explain chains with a ~1-yr spacing that the Kepler pipeline also made into TCEs (KIC 10275409, 7418766). The 47 transits of the circumbinary controls are untouched. The next 5000 quiet dwarfs without a KOI (`scripts/select_nokoi.py`, `samples/nokoi_quiet2.csv`): no drifting or missed periodic planet (2 chains, rejected: rolling band; FAP 0.85 on a corrupted light curve); Kepler-456 b (single transit, Wang et al. 2015) found blind; the best single dip, KIC 4640452 (640 ppm, 6.3 h, BKJD 1589.45, no KOI/TCE), is a one-pixel sensitivity drop after a flagged cosmic-ray hit, not a transit: the brightest pixel loses 1134 +- 54 ppm and the other aperture pixels together 369 +- 70 ppm (a transit dims all pixels alike, as Kepler-456 b does); its box shape would also need P ~ 13 d on a circular orbit around this Gaia star (`scripts/pixel_share.py`, `scripts/kic4640452_fit.py`); the same test puts the earlier KIC 9411471 dip in one pixel too; run over all 283 ok single dips with S/N >= 10 of both non-KOI samples (`pixel_share.py --samples`, `results/single_events/singles_pixel_test.csv`): 96 in outer pixels (neighbour stars), 49 not in the pixels at all (PDC), 42 in one pixel, 40 too weak, 49 uniform; among the uniform ones, after eye inspection, lost-light position fits calibrated with injected on-target dips (`pixel_map.py`) and transit fits with Gaia densities (`single_fit.py`), two new long-period single-transit candidates remain: KIC 9775416 (612 ppm, 15.5 h, 3.4 R_Earth, P >= 550 d) and KIC 10556420 (338 ppm, 6.9 h, 1.8 R_Earth, P >= 313 d), plus three weak ones; Kepler PRF fits of the lost light (`scripts/prf_source.py`), calibrated by injecting the dip on the target and on each Gaia neighbour, put both on the target and exclude the two background stars at 2-3" of KIC 9775416 (0 of 40 neighbour injections look like the real dip; controls: Kepler-456 b on target, KIC 3744244 found on its neighbour); no high-resolution imaging exists for either star (ExoFOP, Keck archive); long-period eclipsing binary KIC 10473003 not in the Villanova catalogue (eclipses of 3.6% and 10%, 641.6 d apart); 12 more intervals of systematics (216 in all). Gaia DR3 radial velocities show the weak candidate KIC 4041744 to be a spectroscopic binary (28 km/s range over 28 transits) and keep KIC 10556420 constant; `scripts/gaia_dr4_fetch.py` is ready to fetch everything Gaia DR4 (2 Dec 2026) has on the candidates (tested on DR3, `results/gaia_dr3/`). TESS (9-10 sectors, 2019-2024) cannot see either candidate again: one transit has S/N 1-2.6, and TESS excludes only 1-2% of the periods Kepler allows (`scripts/tess_single.py`, injection-calibrated). [Report](results/single_events/REPORT.md) |
| Stage 7: injection-recovery of the stage-3 search (`scripts/inject_chains.py`, `scripts/sensitivity_map.py`): 4000 planets with sinusoidal TTV (A = 0 or 0.02-2 d) injected into the real light curves of the 3000 quiet dwarfs without a KOI and searched exactly as the data | The TTV amplitude does not change recovery (P 20-100 d: 100% at every amplitude). Recovered: >= 93% of 3-10 R_Earth planets at 20-200 d, 78-89% at 2-3 R_Earth, 20-44% at 1-2 R_Earth; 50% at a per-transit S/N of ~9 (DR25 CDPP). Losses at 200-500 d (~20%) come from chains of only 3-4 transits losing one to a data gap, the common-mode veto or noise. With no detection, fewer than 3.8% of quiet dwarfs host a 3-10 R_Earth planet at 20-200 d that the Kepler pipeline missed (90%; < 4.6% for 2-3 R_Earth). Repeated on the next 5000 (noisier) stars with 3000 more trials: the same 50% point at S/N ~9; joint 90% limit over 8000 stars: < 1.45% for 3-10 R_Earth and < 2.1% for 2-3 R_Earth at 20-200 d (`sensitivity_map.py --combine`). The DR25 CDPP of 13 of 2192 stars is far too low (KIC 7940959: 31 ppm, the flux scatters ~50x more). [Report](results/single_events/REPORT.md#карта-чувствительности-этап-7-4000-внедрённых-планет) |
| Stage 8: smooth QATS for weak transits with drifting times (`ttv/qats.py`, `scripts/qats_search.py`, `scripts/inject_qats.py`, `scripts/qats_analyze.py`, `scripts/qats_vet.py`): the best sequence of transits on the signed matched-filter series, spacing within +-min(5% P, 1 d) and changing by at most a third of the duration per transit (classic QATS lets noise pick a peak in every window: S/N ~30 with no planet); noise level per (period, duration) from the same search on bumps across stars, normalised again by each star's own bumps; threshold = the largest bump over the sample | 3000 quiet dwarfs without a KOI: nothing above the threshold (best dip zz 7.7, threshold 10.5). Below it dips outnumber bumps (59 vs 12 above zz 5.5), but 63% of these rest on one strong single dip (S/N 6-7), share no dates with other stars, and without their two strongest transits are as weak as ordinary stars; the one even series, KIC 5120793 (70 transits, 19.386 d), is the 28th multiple of its 0.69264-d DR25 TCE. The same 600 injections as stage 7 (P <= 300 d): 1-2 R_Earth recovered 72% (chain search 39%, both 77%), 80-85% at 20-100 d; QATS loses to the chains only at TTV amplitudes > 0.5 d and for circumbinary jitter (Kepler-47 b). [Report](results/qats/REPORT.md) |
| Side study: young brown dwarfs (M6 and later, 1-10 Myr) in K2 (`scripts/young_bd_targets.py`, `scripts/k2_young_bd.py`, `scripts/k2_young_bd_summary.py`, `scripts/k2_young_bd_inject.py`, `scripts/k2_young_bd_vet.py`, `scripts/k2_young_bd_control.py`, `scripts/k2_young_bd_note_fig.py`) and tidal heating of their planets and of moons of free-floating objects (`scripts/tidal_heating.py`) | 183 members of Upper Sco, Oph and Taurus observed by K2; 150 with usable EVEREST light curves (spot modulation by a 3-harmonic Fourier series fitted in overlapping chunks, up to three periods prewhitened in turn, flares masked, dilution by brighter neighbours measured; EVEREST's own outlier flag is ignored because it deletes deep dips: with it the eclipses of two known young eclipsing binaries in Upper Sco nearly vanish, without it both are found at full depth; the young planets K2-33 b and V1298 Tau b, e and c are recovered with EVEREST but not with PDCSAP). EVEREST is half as noisy as PDCSAP for these faint red objects. Iterated BLS (3 passes, ends trimmed) in two period ranges with separate thresholds from inverted light curves: S/N 8.7 at 1-40 d and 14.8 at 0.2-1 d (boxes longer than 4.5 h and host-based duration limits were tried and raised the thresholds without gaining sensitivity). No planet candidate in either source: automatic vetting metrics (events too short, signal in one pipeline only, bumps at the same period) and inspection explain every signal as one- or two-cadence events, pipeline artefacts, rotation residuals, a campaign systematic, an asteroid crossing, disk variability and dippers. Injection-recovery through the whole pipeline (3260 planets) puts the 50 % point at analytic S/N 9.7, near the threshold. Median smallest radius 2.8 R_Earth at 1.2 d, 3.4 at 3 d (Upper Sco 2.5 / 3.1); 90 % limits at 1-20 d: < 0.15 for giant planets, < 0.18 above 6 R_Earth, < 0.26 above 4 R_Earth, < 0.40 above 3 R_Earth; expected yield of 2-4 R_Earth planets 0.5-1.7. Tides: at 1-10 Myr every orbit K2 can see is too hot; tides alone heat a surface to liquid water only in the Io/runaway regime, but keep ice-covered oceans for P ~ 2-10 d, e ~ 0.001-0.05 around a 4 M_Jup object at any age (with resonant pumping of e). [Report](results/k2_young_bd/REPORT.md), [draft research note](results/k2_young_bd/note/note.pdf) |

Group timing (`ttv/grouped.py`) for transits too shallow to time one by one: k consecutive transits share
one offset, searched over +-P/2 with a local quadratic baseline on the raw flux (flattening first would
remove up to half the depth of a shallow transit); the smallest k that works is chosen per target.

TESS continuation of a Kepler O-C (`scripts/tess_eclipse_times.py`, per eclipse and per sector) and a
third-body light-travel-time fit (`scripts/ltte_fit.py`):

```bash
.venv/bin/python scripts/tess_eclipse_times.py results/fp_ss_shallow/K00190.01
.venv/bin/python scripts/ltte_fit.py results/fp_ss_shallow/K00190.01 --p3 120 2000
```

```bash
.venv/bin/python scripts/measure_grouped.py K06104.01
.venv/bin/python scripts/run_grouped_sample.py fp_nt_only
.venv/bin/python scripts/inject_grouped.py fp_nt_only
.venv/bin/python scripts/analyze_grouped.py fp_nt_only
.venv/bin/python tests/test_grouped.py
```

Catalogues: the main CDS VizieR server may be unreachable; the Tokyo mirror `http://vizier.nao.ac.jp/viz-bin/asu-tsv?-source=<catalogue/table>&<column>=<value>` works
(in astroquery: `Vizier.VIZIER_SERVER = "vizier.nao.ac.jp"`). Holczer et al. 2016 is `J/ApJS/225/9/table3`,
the Villanova Kepler EB catalogue is `J/AJ/151/68/catalog`, Kepler triples (Borkovits et al. 2016) are `J/MNRAS/455/4136`.

### Running a sample

```bash
.venv/bin/python scripts/run_sample.py samples/fp_nt_only.csv --name fp_nt_only
.venv/bin/python scripts/analyze_sample.py fp_nt_only
```

Resumable; only a few per-KOI result folders (reviewed objects, controls) are kept in git.
