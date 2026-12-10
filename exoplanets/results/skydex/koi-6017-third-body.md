---
id: koi-6017-third-body
name: KOI-6017 (KIC 5961350)
short_description: "Eclipsing star pair tugged by a hidden third star, seen in eclipse timing and confirmed by Gaia DR4"
subtitle: 5.26-d eclipsing binary · Kepler + TESS eclipse-timing arc · Gaia DR4 acceleration at 18.8 sigma
claim: "The 5.26-day eclipsing binary KOI-6017 (KIC 5961350) has an unseen third body on an orbit longer than ~6.5 years: Kepler primary and secondary eclipses drift along the same curved timing arc, TESS shows the arc turning over, and Gaia DR4 independently finds an accelerating astrometric solution (significance 18.8) of the same order of magnitude."
claim_type: new discovery
status: candidate
kind: hierarchical-triple
moving: false
discoverer: "Vladimir Moor (@VladimirMoor), with Claude (AI agent)"
discovered_date: "2026-11-03"
viewer: data-plot
coords:
  ra_deg: 292.174471
  dec_deg: 41.29064
  epoch_mjd: null
identifiers:
- KOI-6017
- KIC 5961350
- TIC 137410446
- Gaia DR4 2053604669465240704
- Gaia DR3 2053604669465240704
- 2MASS J19284187+4117263
images:
  cutout: null
  survey: auto
  fov_arcsec: 60
  blink_surveys: [dss2, ps1]
summary_rows:
- label: binary
  value: "P = 5.2626542 d, eclipse depth 2.2% (Kepler)"
  dim: "secondary 323 ppm at phase 0.4983"
- label: Kepler timing
  value: "curvature -8.73 ± 0.14 min per (1000 d)^2"
  dim: "245 primaries; line-of-sight acceleration -1.33 km/s/yr (2009-2013)"
- label: secondary eclipses
  value: "curvature -7.0 ± 3.8, same sign"
  dim: "apsidal motion would flip the sign; excluded at ~4 sigma"
- label: TESS
  value: "-17 ± 23, +4 ± 19, +18 ± 20 min"
  dim: "Kepler parabola predicts -81, -137, -201 min: excluded at 3.5-11 sigma"
- label: Gaia DR4
  value: "acceleration 0.115 ± 0.009 mas/yr^2 (0.67 km/s/yr)"
  dim: "JerkColour solution, significance 18.8, RUWE 0.96, d = 1231 pc"
- label: third body
  value: "P3 > ~2400 d; ~0.1-1 Msun at ~3-11 au"
  dim: "order of magnitude; accelerations measured at different epochs"
viewer_data:
  export_pill: "Same timing arc in primary and secondary eclipses; Gaia DR4 sees the pull"
  plot:
    mode: timeseries
    x_label: Year
    y_label: "Eclipse time minus linear Kepler ephemeris (min)"
    y_ref: 0
    legend_pos: bottom-left
    series:
    - label: Kepler primary eclipses (245, bins of 10)
      points:
      - [2009.4274, -2.05, 0.08]
      - [2009.6003, -1.48, 0.06]
      - [2009.7675, -1.07, 0.05]
      - [2009.9159, -0.88, 0.09]
      - [2010.0773, -0.4, 0.07]
      - [2010.23, -0.07, 0.08]
      - [2010.3813, 0.22, 0.06]
      - [2010.5383, 0.49, 0.07]
      - [2010.7098, 0.52, 0.07]
      - [2010.864, 0.74, 0.07]
      - [2011.0599, 0.95, 0.09]
      - [2011.2343, 1.11, 0.07]
      - [2011.3971, 1.06, 0.09]
      - [2011.5412, 1.16, 0.06]
      - [2011.6852, 1.08, 0.05]
      - [2011.8293, 0.87, 0.04]
      - [2011.9907, 0.68, 0.09]
      - [2012.1506, 0.43, 0.06]
      - [2012.3192, 0.03, 0.1]
      - [2012.4777, -0.38, 0.09]
      - [2012.6362, -1.18, 0.08]
      - [2012.7904, -1.8, 0.08]
      - [2012.969, -2.72, 0.12]
      - [2013.1923, -3.99, 0.11]
      - [2013.3091, -4.8, 0.15]
    - label: Kepler secondary eclipses (103 pairs, bins of 6)
      points:
      - [2009.4255, 1.29, 3.02]
      - [2009.6176, -3.34, 2.36]
      - [2009.8818, -2.0, 2.3]
      - [2010.0931, -2.18, 2.29]
      - [2010.3381, 0.91, 1.51]
      - [2010.5686, 0.07, 3.44]
      - [2010.7415, 0.25, 2.62]
      - [2010.9696, 1.33, 1.6]
      - [2011.2026, -1.7, 3.04]
      - [2011.4091, 1.52, 2.03]
      - [2011.6636, 4.1, 2.95]
      - [2011.9182, 1.32, 3.4]
      - [2012.1631, 2.03, 1.2]
      - [2012.3696, 1.19, 2.72]
      - [2012.6002, -0.23, 1.89]
      - [2012.8067, -1.82, 1.91]
      - [2013.0348, -1.65, 2.52]
    - label: TESS QLP (each point 6-24 eclipses)
      points:
      - [2019.581, -16.8, 22.7]
      - [2022.0737, 4.4, 18.8]
      - [2024.343, 18.0, 19.6]
reproduce:
  command: null
  files:
  - path: findings/code/koi-6017-third-body/eclipse_times.csv
    label: "All eclipse times used: Kepler primaries, Kepler secondary pairs, TESS seasons (BKJD, O-C and error in minutes against the linear Kepler ephemeris)"
  repo: null
  data_inputs: "Kepler long-cadence PDCSAP light curves (MAST, Q0-Q17); TESS QLP light curves, sectors 14, 40, 41, 54, 55, 74, 75, 81, 82 (MAST); Gaia DR4 gaiadr4.nss_acceleration_astro (ESA Gaia archive)"
credit:
  observed_by: "NASA Kepler and TESS missions; ESA Gaia"
  measured_by: "Vladimir Moor, with Claude (AI agent)"
  found_by: "Vladimir Moor, with Claude (AI agent)"
data:
  survey: "Kepler, TESS, Gaia"
  release: "Kepler DR25 light curves; TESS QLP; Gaia DR4"
  usage_rules: "Public archive data (MAST, ESA Gaia archive); cite the missions and Gaia DR4 acknowledgement"
known_check:
  date: "2026-12-10"
  sources: [arXiv search, NASA Exoplanet Archive (KOI table), ExoFOP (TIC 137410446), VizieR J/AJ/151/68 (Kirk+2016 Kepler EB catalogue), VizieR J/MNRAS/455/4136 (Borkovits+2016 Kepler ETV triples), VizieR J/AJ/147/45 (Conroy+2014 ETVs), VizieR J/ApJS/225/9 (Holczer+2016 TTVs), SIMBAD (22 references), Skydex index]
  result: "Known as a detached eclipsing binary (Kirk+2016: P 5.26267 d, morphology 0.14). No third body or eclipse-timing variation listed in Borkovits+2016, Conroy+2014 or Holczer+2016, and none found in the literature. ExoFOP lists no imaging, spectroscopy or stellar companions. SIMBAD lists 22 references, none about a third body or timing variations. ADS full text not checked."
reported_to: "not yet"
---

## Evidence
- **Same signal in two independent eclipse sets.** The primary eclipses (245 timed, median error 0.22 min) follow a smooth parabola over the 4 Kepler years: chi2 570 for a parabola vs 1900 for a sinusoid. The secondary eclipses (timed in 103 pairs) curve with the same sign (-7.0 ± 3.8 vs -8.73 ± 0.14 min per (1000 d)^2). Apsidal motion would shift primaries and secondaries in opposite directions, so it is excluded at ~4 sigma. A light-travel-time or dynamical pull on the whole pair shifts both the same way.
- **Not starspots.** The timing residuals do not correlate with the local flux slope or level around each eclipse (p = 0.96 and 0.67), and there is no seasonal (Kepler quarter) pattern.
- **The arc turns over.** TESS QLP eclipse times in 2019, 2021-22 and 2023-24 lie at -17 ± 23, +4 ± 19 and +18 ± 20 min from the Kepler linear ephemeris. Extending the Kepler parabola would have put them at -81, -137 and -201 min, which is excluded at 3.5, 7 and 11 sigma. A curvature that reverses is what an orbit does; a steady period change (mass transfer, magnetic braking) does not.
- **Independent confirmation by Gaia DR4.** gaiadr4.nss_acceleration_astro has a JerkColour solution for this source: acceleration (ra, dec) = (0.0915 ± 0.0061, -0.0691 ± 0.0061) mas/yr^2, significance 18.8, with a non-zero time derivative. This is astrometry, measured without any photometric timing.

## Measured
- Binary: P = 5.262654246 ± 0.000000126 d, T0 = BKJD 135.626897 ± 0.000019. Kepler eclipse depth 2.2%, duration 3.4 h; secondary 323 ppm at phase 0.4983.
- Kepler timing curvature: -8.73 ± 0.14 min per (1000 d)^2 (primaries), -7.0 ± 3.8 (secondaries).
- TESS (QLP, combined per season): see the plot and the Evidence section.
- Gaia DR4: parallax 0.812 mas (1231 pc); RUWE 0.96; acceleration 0.115 ± 0.009 mas/yr^2 total; derivative 0.027 mas/yr^3.

## Inferred
- Line-of-sight acceleration from the Kepler curvature: 1.33 km/s/yr (2009-2013). Sky-plane acceleration from Gaia: 0.67 km/s/yr at 1231 pc (reference epoch 2017.5).
- A light-travel-time fit to Kepler + TESS gives chi2 230 for 241 degrees of freedom (9942 without a third body), with outer period P3 > ~2400 d and no upper limit.
- If both accelerations are combined as if simultaneous, the third body would be ~0.1-1 Msun at ~3-11 au (2-9 mas on the sky). Because the two were measured years apart and the acceleration is changing, this is an order-of-magnitude estimate only. A ~6 au orbit around a ~2.3 Msun total mass gives P3 ~ 10 yr, consistent with the timing lower limit.

## Confidence
High that a third body exists: two independent methods (eclipse timing in two eclipse sets, and Gaia astrometry) agree, and the spot and apsidal-motion explanations are tested and fail. The companion's mass and period are not constrained beyond the ranges above. This is a judgment from the separate tests, not a single computed probability.

## Left out
- 20 Kepler eclipses flagged edge, gap-alias, no-data or weak in the timing pipeline; 35 secondary pairs flagged weak, low-coverage or gap-alias.
- TESS eclipses are combined per season because single TESS eclipses are too noisy at Tmag 13.1.
- Gaia DR4 radial velocities: the eclipsing pair itself dominates them, so they are not used.

## Open questions
- The outer period and mass: more TESS seasons, or archival APOGEE spectra: Canas et al. (2023) list 25 visits over a 263-day baseline, too short for the multi-year trend; a long radial-velocity series would give the mass function of the outer orbit.
- Joint fit of Gaia DR4 epoch astrometry with the eclipse timing, once the DR4 epoch data service is available.
- No high-resolution imaging exists. The companion at ~2-9 mas cannot be resolved, but imaging (including the public Roman F146 frames of November 2026) can exclude unrelated neighbours beyond ~0.2".

## Reproduce
The eclipse times are attached as findings/code/koi-6017-third-body/eclipse_times.csv. Each Kepler eclipse was timed by fitting a fixed eclipse template (depth 2.19%, duration 3.36 h) to the long-cadence PDCSAP light curve after local detrending; secondary eclipses were timed in pairs; TESS QLP eclipses were stacked per season. O-C is relative to T0 = BKJD 135.626897, P = 5.262654246 d. The analysis code is in a private repository and is available on request.

## Corrections
(none yet)
