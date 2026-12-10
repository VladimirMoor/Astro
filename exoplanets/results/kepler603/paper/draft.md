# An unseen giant planet near the 3:1 and 2:1 resonances shapes the large transit-timing variations of Kepler-603 b and c

*Draft, 10 December 2026. Authors: TBD. Prepared with Claude (AI agent). Every citation marked [verify] comes from
a literature search that was not read in full; check it before submission.*

## Abstract

Kepler-603 (KOI-564, KIC 6786037) hosts three transiting planets: b (21.07 d), c (127.9 d) and d (6.2 d). The
transits of b follow an arc of ~40 h peak-to-peak around the best linear ephemeris (a 2.5-d drift against the
catalogue ephemeris by the end of the Kepler mission), among the largest transit-timing variations (TTVs) of any Kepler planet; c shows an arc
of the same shape and phase with a ~1.5-h range. Neither pair is near a first-order resonance (P_c/P_b = 6.07,
P_b/P_d = 3.39), so the perturber is not one of the transiting planets. We fit the 57 transit times of b and 8 of c
with an N-body model over a grid of 1840 starting configurations and an MCMC, and filter the solutions by dynamical
stability. The data prefer an unseen planet X with P = 62.82 ± 0.04 d and m sin i = 1.2 (1.0–1.4) M_J (for
M* = 1.1 M☉; 1.3–1.4 M_J for M* = 1.2–1.3 M☉), near the 3:1 resonance with b and the 2:1 resonance with c; b needs
e = 0.20 ± 0.02. A ~28 M⊕ planet at 31.7 d fits worse (Δχ² = 21) and becomes chaotic for any realistic mass of b.
The preferred system is formally chaotic but survives at least 5.8 Myr of direct integration with realistic masses.
Stacking the transits at their measured times, and correcting for the 8% of Kepler-band light from the stellar
companion at 0.085″ (Sullivan et al. 2024), gives R_b = 4.5 ± 0.4 R⊕ and R_c = 10.2 ± 0.5 R⊕ for the stellar radius
implied by the transit of the nearly circular c (1.57 ± 0.08 R☉); the archive default for b is 2.65 R⊕. The model
predicts a stellar reflex velocity of 57–60 m/s with a 62.8-d period and transits of c 1–2 d later than the linear
ephemeris (±1.2 d), both testable now.

## 1. Introduction

Large TTVs reveal planets that do not transit (e.g. Kepler-19 c, Ballard et al. 2011; Kepler-46 c, Nesvorný et al.
2012 [verify]). The TTVs of Kepler-603 b are listed in the catalogues of Mazeh et al. (2013) and Holczer et al.
(2016) [verify], and Kane et al. (2019) [verify] rated them among the strongest; the TTV of c is flagged in the NASA
Exoplanet Archive (`ttv_flag = 1`) while b's is not (`ttv_flag = 0`). The presence of a perturber has been suggested
(Jontof-Hutter et al. 2022 [verify]), but we found no published dynamical solution, no forecast and no radius that
accounts for the drifting transits. Here we provide all three.

## 2. Data and transit times

- Kepler long-cadence PDCSAP light curves, quarters 1–17.
- Times of b and c: each transit fitted with a fixed template and a local quadratic baseline; transits of the other
  planets masked. b: 34 times with secure detections plus 23 epochs taken from Holczer et al. (2016) where our
  detection threshold was not met (57 in all); our times agree with Holczer's at the overlapping epochs. c: 8 times,
  median error 3 min. d (210 ppm) is too shallow for individual times.
- O−C against the best linear ephemeris: b shows an arc of ~40 h range (χ² 49 000 for a line, 127 for a line plus a
  sinusoid, 30 dof); c an arc of ~1.5 h (χ² 645 → 0.9 for 4 dof) with the same super-period (best 3380 d, allowed
  2600–7000 d) and the same phase (minimum at BKJD 950–1000).
- Not light-travel time: a distant companion would shift both planets by the same amount; b's O−C range is 25×
  larger than c's.

Figure 1: O−C of b and c (`oc_bc.png`).

## 3. Transit shape and planet radii

Stacking on a linear ephemeris smears b's transit: the catalogue depth (422 ppm on a linear fold) is half the true
one. Stacked at the measured times (37 transits), b has depth 783 ± 17 ppm, R_p/R* = 0.0254 ± 0.0018, duration
7.8 ± 0.4 h; Holczer's times give 775 ± 17 ppm, and a 0.5-d offset gives 0 ppm. For c (6 clean transits):
R_p/R* = 0.0571 ± 0.0010, a/R* = 72.1 (69.3–73.5), b = 0.18, duration 14.6 h.

**Stellar companion.** Keck/NIRC2 resolves a companion at 85 ± 5 mas, PA 236°, ΔKp = 1.84 ± 0.15 (Sullivan et al.
2024); earlier Robo-AO, DSSI and AstraLux images (Furlan et al. 2017) reached only 0.2–0.3″. Their SED decomposition
gives 6604 K and 1.341 R☉ for the primary, 4859 K and R₂/R₁ = 0.552 for the companion, i.e. 8.0% of the Kepler-band
light from the companion. The companion explains the Gaia RUWE of 2.1 (DR3 and DR4). Both planets orbit the primary:
their transit shapes imply a host density of 0.31–0.35 ρ☉, while the K-type companion would have ~1.5–2 ρ☉.

**Stellar radius.** The N-body solution gives c a nearly circular orbit (e = 0.011 ± 0.006), so its transit measures
the stellar density directly: ρ* = 0.308 ± 0.021 ρ☉, hence R* = 1.57 ± 0.08 R☉ for M* = 1.2 ± 0.15 M☉, consistent with
Gaia DR2-based radii (1.55–1.60 R☉; Fulton & Petigura 2018, Berger et al. 2018) but not with the 1.34 R☉ of the SED
decomposition, which would imply ~0.5 ρ☉. A spectroscopic temperature would settle this.

| | R* (R☉) | R_b (R⊕) | R_c (R⊕) |
|---|---|---|---|
| This work, R* from the density of c | 1.57 ± 0.08 | 4.5 ± 0.4 | 10.2 ± 0.5 |
| This work, R* of the primary from Sullivan et al. (2024) | 1.34 ± 0.04 | 3.9 ± 0.3 | 8.7 ± 0.3 |
| NASA Exoplanet Archive default | 1.01 | 2.65 | — |

Both rows include the companion's dilution. The archive mass of b (7.5 M⊕) comes from a mass–radius relation for
2.65 R⊕ and should not be used.

## 4. Dynamical model

**Setup.** Star plus b, c and an unseen X, coplanar and edge-on (the fit changes little up to ~30° of mutual
inclination of X, and ~2° suffices for X not to transit); d is neglected. Transit times from TTVFast (Deck et al.
2014); 15 free parameters (period, reference transit time, √e cos ω, √e sin ω and mass of each planet). Mass priors:
b 1–60 M⊕, c 10–300 M⊕.

**Grid.** 230 starting periods of X from 8 to 110 d × 4 phases × 2 masses = 1840 least-squares fits, each checked with
MEGNO over 10⁵ orbits of b (REBOUND/WHFast). Only 12% of all fits are stable.

| Solution | χ² (65 times) | MEGNO |
|---|---|---|
| b and c only | 86 600 | — |
| **X at 62.85 d, 1.07 M_J, e = 0.015** | **151.6** | 2.0 |
| X at 31.73 d, 28 M⊕, e = 0.19 | 172.2 | 1.85 (chaotic for m_b ≥ 8 M⊕) |
| X near 42 d (2:1 with b) | 194–212 | ≥ 2.2 or unstable |
| other periods 8–110 d | ≥ 200 | mostly unstable |

**MCMC** (emcee; 64 walkers, 122 000 steps, first half discarded; a free scaling f of the timing errors; a prior
tying the circular-orbit density from b's transit to the stellar density):

| Parameter | Median (68%) | Stable subset (71 of 400) |
|---|---|---|
| P_X | 62.82 ± 0.04 d | 62.80 ± 0.04 |
| m_X sin i (M* = 1.1 M☉) | 1.20 (0.97–1.41) M_J | 1.13 (0.97–1.39) |
| e_X | 0.013 ± 0.003 | 0.012 |
| e_b, ω_b | 0.196 ± 0.017, ~32° | 0.195 |
| e_c | 0.011 ± 0.006 | — |
| m_b | 16 (7–31) M⊕ (prior-dominated) | 11 (5–17) |
| m_c | 105 (68–143) M⊕ | 90 (68–117) |
| f | 1.68 (1.52–1.87) | — |
| K from X | 57 (48–66) m/s | 54 (46–67) |

The autocorrelation time (~6700 steps) keeps growing, so the chain is not formally converged (~9τ in the kept half,
~580 independent samples); the intervals are indicative. The timing errors are underestimated by ~1.7× (red noise,
spots, or the neglected d).

TTVs constrain m_X/M*, so m_X scales with the stellar mass: 1.3–1.4 M_J for M* = 1.2–1.3 M☉, and K ∝ M*^{1/3} gives
59–60 m/s.

**Tension.** With e_b = 0.20 and ω ≈ 32°, the circular-orbit density from b's transit should be ~1.44× the true
density (~0.44 ρ☉ for 0.31 from c); it is 0.35 ρ☉ (a/R* = 22.7), a ~1.5–2σ difference.

**Stability.** 18% of 400 posterior samples are regular (MEGNO < 2.1 over ~6000 yr); the regular fraction falls from
33% for m_b = 1–5 M⊕ to 5% for 20–60 M⊕. Direct integrations of the best solution (stopped at a b–X approach
closer than 3 mutual Hill radii or an ejection) survive 0.58 Myr for m_b = 3 and 8 M⊕ and 5.8 Myr for 15 and 25 M⊕;
semi-major axes vary by 2–4%, eccentricities wander up to 0.3 (b), 0.08 (X), 0.09 (c). The system is chaotic but
long-lived; Gyr stability is not demonstrated.

## 5. Predictions

1. **Radial velocities:** K = 57–60 m/s with P = 62.8 d (the 31.7-d alternative gives ~5 m/s). At V ≈ 15 this is
   within reach of HARPS-N, HIRES or similar in one season. The companion contributes ~8% of the optical light and
   slightly lowers the measured K.
2. **Transits of c** (BKJD = BJD_TDB − 2454833; MCMC median and 68% range, all samples):

| Date (≈) | Linear ephemeris | N-body |
|---|---|---|
| 2027-03-12 | 6641.96 | 6643.24 (6641.94–6644.44) |
| 2027-07-17 | 6769.87 | 6771.01 (6769.69–6772.24) |
| 2027-11-22 | 6897.78 | 6898.77 (6897.39–6900.01) |
| 2028-03-29 | 7025.69 | 7026.50 (7025.14–7027.74) |

   A transit of 0.39% depth and 14.6 h; a single new time would shrink the model sharply.
3. TESS (sectors 74, 75, 81, 82; 2-min cadence) covers one transit of c (sector 74) at ~2000 ppm noise per transit
   window and cannot time it; b's transits have S/N ~0.5 each.
4. Gaia: X shifts the star by ~0.2 μas, far below Gaia's reach; the elevated RUWE comes from the stellar companion.

## 6. Conclusions

The TTVs of Kepler-603 b and c are best explained by a non-transiting ~1.2–1.4 M_J planet at 62.8 d near the 3:1 and
2:1 resonances with b and c. b is a 4–4.5 R⊕ sub-Saturn on an eccentric orbit, c a ~9–10 R⊕ giant. The solution is
testable with RVs (57–60 m/s) and with one new transit of c.

## Reproducibility

Code: `scripts/run_sample.py`, `fit_ttv_transit.py`, `kepler603_ttv.py`, `kepler603_dynamics.py`,
`kepler603_solutions.py`, `kepler603_mcmc.py`, `kepler603_inclination.py`, `kepler603_longterm.py`,
`results/kepler603/tess_c_scan.py`. Numbers: `results/kepler603/REPORT.md`, `mcmc_summary.json`, `dynamics_solutions.csv`.

## To do before submission

- Read and cite properly: Mazeh et al. 2013, Holczer et al. 2016, Kane et al. 2019, Ofir et al. 2018, Wu et al. 2023,
  Jontof-Hutter et al. 2022, Sullivan et al. 2024, Furlan et al. 2017; full-text ADS search for KOI-564.
- A converged sampler (parallel tempering or resonant-angle parametrisation) and a joint fit with the density of c as
  the stellar-density constraint instead of the Gaia prior.
- Group timing of d and whether it matters dynamically.
- Gyr-scale integrations of a few posterior samples (heavy; at low CPU load only).
- Figures: O−C with model, stacked transits, posterior corner, stability map, c forecast.
- Choose the venue: AJ / MNRAS paper, or RNAAS for the prediction alone.
