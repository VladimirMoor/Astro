---
id: kepler-603-hidden-giant
name: Kepler-603 (KOI-564)
short_description: "Hidden giant planet tugs a Kepler planet's transits off schedule by up to a day"
subtitle: 3 transiting planets · b's transits drift ±12 h · N-body fit points to an unseen ~1.25 M_J planet at 62.8 d
claim: "The large transit-timing variations of Kepler-603 b (21.07 d) and c (127.9 d) are best explained by a non-transiting planet candidate at P ≈ 62.85 d (62.77-62.92) with m sin i ≈ 1.25 M_J (0.9-1.7), near the 3:1 resonance with b and the 2:1 resonance with c; it predicts a ~55 m/s (40-75) stellar radial-velocity signal and transits of c about a day after the linear ephemeris."
claim_type: new discovery
status: candidate
kind: non-transiting-exoplanet
moving: false
discoverer: "Vladimir Moor (@VladimirMoor), with Claude (AI agent)"
discovered_date: "2026-11-03"
viewer: figure
coords:
  ra_deg: 294.28098607612
  dec_deg: 42.29094281214
  epoch_mjd: null
identifiers:
- Kepler-603
- KOI-564
- KIC 6786037
- TIC 270948636
- Gaia DR3 2077556465126659456
- 2MASS J19370743+4217274
images:
  cutout: null
  survey: auto
  fov_arcsec: 60
  blink_surveys: [dss2, ps1]
  figure: findings/assets/kepler-603-hidden-giant/oc.webp
  figure_caption: "Transit times of Kepler-603 b (top) and c (bottom) minus the best linear ephemeris, with the best dynamically stable N-body model (unseen planet at 62.85 d; masses for M* = 1.1 Msun)."
summary_rows:
- label: planet b
  value: "P = 21.07 d, transits drift ±12 h (40 h peak-to-peak)"
  dim: "57 transit times (34 this work, 23 Holczer+2016)"
- label: planet c
  value: "P = 127.9 d, same-shaped arc of ~1.5 h"
  dim: "8 transit times, median error 3 min"
- label: no resonance between known planets
  value: "P_c/P_b = 6.07, P_b/P_d = 3.39"
  dim: "so the perturber is not one of the transiting planets"
- label: N-body grid
  value: "1840 fits, unseen planet at 8-110 d"
  dim: "best: χ² 151.6 at 62.85 d vs 86 600 with b and c alone; next: 172 at 31.7 d (chaotic)"
- label: unseen planet
  value: "P ≈ 62.85 d (62.77-62.92), m sin i ≈ 1.25 M_J (0.9-1.7)"
  dim: "68% ranges from a profile likelihood, M* = 1.24 Msun; near 3:1 with b and 2:1 with c"
- label: radii
  value: "b 4.3-4.6 R_E, c 9.7-10.4 R_E"
  dim: "stacked at measured times, corrected for a 0.085\" stellar companion (archive default for b: 2.65)"
- label: test
  value: "RV K ≈ 55 m/s (40-75) at 62.8 d; c transits ~1 d late"
  dim: "next transits of c (68%): 2027 Mar 9-13, Jul 15-19, Nov 20-24"
reproduce:
  command: null
  files:
  - path: findings/code/kepler-603-hidden-giant/transit_times.csv
    label: "All 65 transit times used (b and c; BKJD, error, O-C in hours against the linear ephemeris, source)"
  repo: null
  data_inputs: "Kepler long-cadence PDCSAP light curves, Q1-Q17 (MAST); Holczer et al. 2016 transit times (VizieR J/ApJS/225/9); TESS 2-min SPOC light curves, sectors 74, 75, 81, 82 (MAST)"
credit:
  observed_by: "NASA Kepler and TESS missions"
  measured_by: "Vladimir Moor, with Claude (AI agent); 23 of the b times from Holczer et al. 2016"
  found_by: "Vladimir Moor, with Claude (AI agent)"
data:
  survey: "Kepler, TESS"
  release: "Kepler DR25 light curves; TESS SPOC"
  usage_rules: "Public archive data (MAST); cite the Kepler and TESS missions and Holczer et al. 2016 for their transit times"
known_check:
  date: "2026-12-10"
  sources: [Skydex findings, NASA Exoplanet Archive, SIMBAD (67 references), arXiv search, VizieR J/ApJS/208/16 (Mazeh+2013), VizieR J/ApJS/225/9 (Holczer+2016), VizieR J/AJ/156/264 (Fulton & Petigura 2018), VizieR J/AJ/168/129 (Sullivan+2024), Ford+2012 ApJ 756 185, Steffen+2012 ApJ 756 186, Ofir+2018 ApJS 234 9, Kane+2019 AJ 157 171, Bovaird+2015 MNRAS 448 3608, Holczer+2015 ApJ 807 170, Leleu+2021 A&A 655 A66, Cañas+2023 ApJS 265 50, Wu+2023 AJ 165 171, Jontof-Hutter+2022 AJ 164 42]
  result: "The TTVs are catalogued (Mazeh+2013, Holczer+2016, Ofir+2018, Kane+2019 rate b and c 9 of 9), and Wu+2023 attribute c's TTVs statistically to a nearby companion without a system-specific analysis. Jontof-Hutter+2022 excluded the system as 'likely noninteracting'. Bovaird+2015 predict an extra planet at 530 ± 110 d from a Titius-Bode extrapolation (not dynamical). All 67 SIMBAD references screened. No published N-body solution, perturber period or mass, or transit forecast found. No ADS full-text search."
reported_to: "not yet"  # published on Skydex 2026-12-11: https://skydex.org/kepler-603-hidden-giant (macrogrants/skydex PR 329); updated 2026-12-13 with the profile-likelihood ranges (PR 1118)
---

## Evidence
- **The timing variations are real and large.** Each transit of b was fitted individually; our times agree with Holczer et al. (2016) where both exist. Stacking b's transits at the measured times gives a clean 783 ppm, 7.8-h transit; stacking on the catalogue's linear ephemeris smears it to 434 ppm, and a deliberate 0.5-d offset gives nothing.
- **Both planets feel the same perturber.** c (independent times, median error 3 min) shows an arc of the same shape and phase as b's (super-period ~3400 d, minimum at BKJD 950-1000). A distant companion's light-travel time would shift both planets equally; b's arc is 25 times larger than c's, so it is a dynamical effect.
- **The known planets cannot do it.** No pair is near a first-order resonance (P_c/P_b = 6.07, P_b/P_d = 3.39). An N-body fit with b and c alone gives χ² = 86 600 for 65 times.
- **A systematic search, not a single fit.** 1840 N-body fits (TTVFast) with a third, unseen planet started at 230 periods from 8 to 110 d, each checked for chaos with MEGNO (REBOUND). The best dynamically regular solution is at 62.85 d (χ² 151.6); the best alternative, 28 M_E at 31.7 d, is worse by Δχ² = 21 and chaotic for any realistic mass of b; solutions near 42 d (2:1 with b) are ≥ 194 and unstable.
- **No better solution elsewhere.** A global nested-sampling search (dynesty, three runs, 16-32 million likelihood evaluations each) found only eccentric families (e_b = 0.42-0.69 with a 27-47 M_E perturber at 62.9 or 64.0 d). All fit worse (Δln L ≥ 8.4) and need the timing errors inflated 2.1-3.0×. In 21 of 24 such systems integrated with IAS15, planets are ejected or orbits are disrupted within 12 000 yr. The other 3 survive 10⁵ yr but are strongly chaotic.
- **Long-lived.** 32 MCMC samples (16 regular, 16 chaotic by MEGNO) integrated for 5.8 Myr each: all 32 survive, with eccentricities staying below 0.3. The system is formally chaotic but does not break up; Gyr stability is not shown.

## Measured
- Transit times: 57 of b (34 this work, 23 from Holczer+2016), 8 of c (attached).
- b: O-C range 40 h around the best linear ephemeris (χ² 49 000 for a line, 30 dof). c: range ~1.5 h (χ² 645 for a line).
- Stacked at measured times: b 783 ± 17 ppm, 7.8 ± 0.4 h; c 3934 ± 114 ppm, 14.6 h, R_p/R* = 0.0571 ± 0.0010, a/R* = 72.1, impact parameter 0.18.
- Stellar density from the transit of the nearly circular c: 0.308 ± 0.021 solar.

## Inferred
- Unseen planet: P ≈ 62.85 d (62.77-62.92), e ≈ 0.015, m sin i ≈ 1.25 M_J (68%: 0.9-1.7; 95%: 0.5-2.1) for M* = 1.24 Msun (masses scale with M*; TTVs constrain m/M*). The ranges come from a profile likelihood: m_X is fixed on a grid and the other 14 parameters are refitted. The MCMC (emcee, 300 000 steps) gave 1.0-1.6 M_J, but it was truncated by a prior bound on the eccentricity of b and never converged. Coplanar, edge-on model; the fit changes little up to ~30° of mutual inclination. The timing errors had to be inflated by 1.6× (red noise, spots or the neglected d).
- b: e ≈ 0.20 (up to ~0.3 for the lightest X: a lighter X needs a more eccentric b), mass poorly constrained (5-30 M_E). c: e ≈ 0.01, ~90-140 M_E.
- Radii (corrected for ~9% of Kepler-band light from a stellar companion at 0.085", Sullivan+2024; R* = 1.49-1.59 Rsun from the CKS isochrones and the density of c): b 4.3-4.6 R_E, c 9.7-10.4 R_E. The archive defaults (b 2.65, c 6.5 R_E) use R* = 1.01 Rsun and a linear-ephemeris stack.
- RV semi-amplitude from the unseen planet: ~55 m/s (40-75) with P = 62.8 d. The 31.7-d alternative would give ~5 m/s.

## Confidence
High that something non-transiting perturbs b and c (the TTVs are large, catalogued by several groups, and the known planets cannot produce them). Moderate (judgment call) that it is the 62.8-d giant: it is the best stable solution of a systematic grid, but no sampler converged: the good region is a thin, strongly curved ridge along which a lighter X trades off against a more eccentric b. So the mass range comes from a profile likelihood rather than a posterior. The timing errors needed inflating. A global search found only worse-fitting eccentric alternatives, mostly unstable, but a different family cannot be fully excluded without new data.

## Left out
- Planet d (6.2 d, 210 ppm) is too shallow for individual transit times. It is left out of the dynamics: adding it with 2-15 M_E changes χ² by less than 0.6, and its own TTVs (~0.8 min) are unmeasurable.
- Transits of b flagged as partial, in data gaps or below our detection threshold; 23 of these epochs use Holczer+2016 times instead.
- TESS (sectors 74, 75, 81, 82) covers one transit of c at ~2000 ppm noise per transit window and cannot time it; b's TESS transits have S/N ~0.5 each.
- Gaia: the unseen planet would move the star by ~0.2 μas, undetectable; the RUWE of 2.1 comes from the stellar companion.

## Open questions
- Radial velocities: K ≈ 55 m/s (40-75) at 62.8 d is within reach of HARPS-N or HIRES at V ≈ 15 in one season. This is the decisive test. Existing APOGEE RVs (25 visits over 263 d; DR17 scatter 0.25 km/s with 0.12 km/s errors) are too imprecise.
- Next transits of c (0.39% deep, 14.6 h): model median 2027-03-11, 2027-07-17, 2027-11-22, 2028-03-28, about 1 d after the linear ephemeris, with 68% ranges of ~3 d (observe from ~1 d before to ~3 d after the linear time). These ranges come from the truncated MCMC and are probably somewhat too narrow. One new time would sharply narrow the model.

## Reproduce
Transit times are attached as findings/code/kepler-603-hidden-giant/transit_times.csv. Each Kepler transit was fitted with a fixed template and a local quadratic baseline on long-cadence PDCSAP data, with the other planets' transits masked. Dynamics: TTVFast for transit times, REBOUND (WHFast, MEGNO over 1e5 orbits of b) for stability, emcee for the posterior (64 walkers, 16 parameters: period, reference time, √e cos ω, √e sin ω and mass of b, c and the unseen planet, plus a timing-error scale). Mass ranges come from a profile likelihood (scipy least_squares, Δχ² scaled by the fitted error factor 1.64²). The global search used dynesty (random-slice nested sampling) and the stability checks used IAS15.

## Corrections
- 2026-12-12: The MCMC posterior was truncated: its prior bound √e_b cos ω_b ≤ 0.4 cut off part of a ridge where a lighter X goes with a more eccentric b. A profile likelihood without that bound keeps the same best fit, but the ranges change: m sin i is 1.25 M_J (0.9-1.7; was 1.3, 1.0-1.6), P is 62.85 d (62.77-62.92; was 62.82 ± 0.03), and K is 40-75 m/s (was 47-70). Added a global nested-sampling search: it found only worse-fitting eccentric families, mostly unstable within 12 000 yr. Added the planet-d test. The forecast windows for c are unchanged but flagged as probably too narrow.
