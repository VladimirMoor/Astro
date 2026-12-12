# An unseen giant planet near the 3:1 and 2:1 resonances shapes the large transit-timing variations of Kepler-603 b and c

*Draft v4, 12 December 2026. Authors: TBD. Prepared with Claude (AI agent). References checked against the
papers, VizieR tables, Crossref and the arXiv API on 10 Dec 2026 (no ADS full-text search). Sect. 4–5 use the MCMC
rerun with the corrected stellar-density prior (300 000 steps), which is not formally converged and was truncated by
a prior bound on the eccentricity of b; the mass range of X now comes from a profile likelihood without that bound,
and a global nested-sampling search was added (Sect. 4).*

## Abstract

Kepler-603 (KOI-564, KIC 6786037) hosts three transiting planets: b (21.07 d), c (127.9 d) and d (6.2 d). The
transits of b follow an arc of ~40 h peak-to-peak around the best linear ephemeris (a 2.5-d drift against the
catalogue ephemeris by the end of the Kepler mission), one of the strongest transit-timing variations (TTVs) among
Kepler planets; c shows an arc of the same shape and phase with a ~1.5-h range. No planet pair is near a first-order
resonance (P_c/P_b = 6.07, P_b/P_d = 3.39), so the perturber is not one of the transiting planets. We fit the 57
transit times of b and 8 of c with an N-body model over a grid of 1840 starting configurations and an MCMC, and
filter the solutions by dynamical stability. The data prefer an unseen planet X with P ≈ 62.85 d (62.77–62.92) and
m sin i ≈ 1.25 M_J (68% range 0.9–1.7, 95% range 0.5–2.1 M_J, for M* = 1.24 M☉), near the 3:1 resonance with b and
the 2:1 resonance with c, with e_b ≈ 0.2 (up to ~0.3 for the lightest X). A global nested-sampling search finds only
worse-fitting families with e_b = 0.4–0.8 and a 20–50 M⊕ perturber, and 21 of the 24 such systems we integrated break
up within 12 000 yr (the other three are strongly chaotic).
A ~28 M⊕ planet at 31.7 d fits worse (Δχ² = 21) and becomes chaotic for any realistic mass of b. The preferred
system is formally chaotic, but all 32 MCMC samples we integrated survive 5.8 Myr. Stacking the transits at their
measured times and correcting for the ~9% of Kepler-band light from the stellar companion at 0.085″ (Sullivan et al.
2024) gives R_b = 4.3–4.6 R⊕ and R_c = 9.7–10.4 R⊕ (the archive default for b is 2.65 R⊕). The model predicts a
stellar reflex velocity of ~57 m/s (47–70) with a 62.8-d period and the next transits of c ~1 d after the linear
ephemeris (68% range −0.7 to +2.5 d in 2027).

## 1. Introduction

Large TTVs can reveal planets that do not transit, as for Kepler-19 c (Ballard et al. 2011) and Kepler-46 c
(Nesvorný et al. 2012). The TTVs of Kepler-603 are well catalogued but have not been modelled:

- Ford et al. (2012) and Steffen et al. (2012), first 16–17 months: b is not flagged (O−C within ±45 min; sinusoid
  S/N 4.6, below their threshold) — the large arc had not yet developed.
- Mazeh et al. (2013): KOI-564.01 (b) has significant TTVs (37 transits; periodogram peak at the ~1050-d baseline
  limit); c is not significant in their data.
- Holczer et al. (2016): both b and c are flagged as having significant TTVs (polynomial model; b's amplitude
  ~900 min, c's ~40 min).
- Ofir et al. (2018): c's TTV detected at high confidence (period 1394 d, amplitude 56 min); b is not in their table.
- Kane et al. (2019): b and c both rated 9 on 9 ("strongest TTV signals"; 134 of ~5930 KOIs); sine fits with periods
  of 1920 d (b, 870 min) and 1454 d (c, 21 min).
- Wu, Rice & Wang (2023): c is one of the warm Jupiters whose TTVs (1236-d period, 31-min amplitude) they attribute,
  statistically, to a nearby planetary companion, with no system-specific analysis.
- Holczer et al. (2015) find no spot-induced TTVs; Leleu et al. (2021) list Kepler-603 among known TTV systems with
  > 3 h amplitude, without analysis.
- Bovaird, Lineweaver & Jacobsen (2015) predict, from a Titius–Bode extrapolation, an extra planet at 530 ± 110 d —
  not a dynamical inference and unrelated to the 62.8-d solution here.
- Jontof-Hutter, Dalba & Livingston (2022) excluded KOI-564 from TTV mass modelling because its known planets have
  period ratios above 4 and are "likely noninteracting".
- The NASA Exoplanet Archive (default parameters: Morton et al. 2016) sets `ttv_flag = 1` for c but 0 for b; the
  listed masses are computed from a mass–radius relation, not measured. d was first reported by Ofir & Dreizler (2013).

We found no published dynamical solution, perturber period or mass, transit forecast, or radius that accounts for the
drifting transits (all 67 SIMBAD references screened by title, the relevant ones read; web and arXiv search; no ADS
full-text search). We provide all four.

## 2. Data and transit times

- Kepler long-cadence PDCSAP light curves, quarters 1–17.
- Times of b and c: each transit fitted with a fixed template and a local quadratic baseline, transits of the other
  planets masked. b: 34 secure times plus 23 epochs from Holczer et al. (2016) where our detection threshold was not
  met (57 in all); our times agree with Holczer's at overlapping epochs. c: 8 times, median error 3 min. d (210 ppm)
  is too shallow for individual times.
- O−C against the best linear ephemeris: b shows an arc of ~40 h range (χ² 49 000 for a line, 127 for a line plus a
  sinusoid, 30 dof); c an arc of ~1.5 h (χ² 645 → 0.9 for 4 dof) with the same super-period (best 3380 d, allowed
  2600–7000 d) and phase (minimum at BKJD 950–1000).
- Not light-travel time: a distant companion would shift both planets alike; b's O−C range is 25× c's.

Figure 1 (`fig1_oc.pdf`): O−C of b and c against the best linear ephemerides, with the best stable N-body solution.

## 3. Star, companion and planet radii

**Host star.** CKS spectroscopy gives T_eff = 5854 ± 60 K and [Fe/H] = +0.34; isochrones give M* = 1.24 ± 0.04 M☉,
R* = 1.52 ± 0.09 R☉ and ρ* = 0.35 (+0.06/−0.05) g cm⁻³ = 0.25 ρ☉ (Fulton & Petigura 2018); Berger et al. (2018) give
1.60 R☉ at 1548 pc. Morton et al. (2016), used by the archive, give 1.01 R☉.

**Stellar companion.** Keck/NIRC2 resolves a companion at 85 ± 5 mas (~130 au), PA 236°, ΔK′ = 1.84 ± 0.15
(Sullivan et al. 2024); earlier Robo-AO, DSSI and AstraLux images reached only 0.2–0.3″ (Furlan et al. 2017). It
explains the Gaia RUWE of 2.1 (DR3 and DR4). Sullivan et al. fit the pair with 6604 K + 4859 K; the CKS temperature
of the composite spectrum (5854 K, ~90% from the primary) suggests a cooler primary. For a 5850-K primary and a
4860-K companion with ΔK′ = 1.84 the companion contributes ~9 ± 2% of the Kepler-band light (Sullivan et al.'s
correction factor implies 8%). The luminosity-based radii above include the companion's light (~18% in K, ~9% in G)
and are therefore 4–9% too large.

**Which star.** Both planets orbit the primary: their transit shapes imply ρ ≈ 0.3 ρ☉, while a K-type companion would
have ~1.5–2 ρ☉ (if b orbited the companion, its radius would be 7.5 R⊕).

**Stellar density from c.** The N-body solution gives c a nearly circular orbit (e = 0.011 ± 0.006), so its transit
measures ρ* directly. Stacked at the measured times (6 clean transits): R_p/R* = 0.0571 ± 0.0010, a/R* = 72.1
(69.3–73.5), b = 0.18, duration 14.6 h, ρ* = 0.308 ± 0.021 ρ☉, i.e. R* = 1.59 ± 0.04 R☉ for M* = 1.24 M☉. The
isochrone density corrected for the companion's light (~0.29–0.31 ρ☉) agrees.

**Planet b** (Figure 2, `fig2_transits.pdf`). Stacking on a linear ephemeris smears the transit (434 ppm on the DR25 ephemeris). At the measured times (37 transits):
783 ± 17 ppm, R_p/R* = 0.0254 ± 0.0018, 7.8 ± 0.4 h; Holczer's times give 775 ± 17 ppm (their own depth: 819 ppm),
and a 0.5-d offset gives 0 ppm.

| | R* (R☉) | R_b (R⊕) | R_c (R⊕) | R_d (R⊕) |
|---|---|---|---|---|
| This work, R* from the density of c | 1.59 ± 0.04 | 4.6 ± 0.4 | 10.4 ± 0.3 | — |
| This work, luminosity radius corrected for the companion | ~1.49 | 4.3 ± 0.4 | 9.7 ± 0.4 | — |
| Fulton & Petigura (2018), no dilution correction | 1.52 | 4.0 ± 0.3 | 9.9 ± 0.7 | 2.1 ± 0.2 |
| Sullivan et al. (2024), primary host, from the DR25 depths | 1.34 | 2.40 ± 0.43 | 7.0 ± 1.3 | 1.58 ± 0.29 |
| NASA Exoplanet Archive default (Morton et al. 2016) | 1.01 | 2.65 | 6.5 | 1.32 |

Both "this work" rows include the dilution correction. Sullivan et al. (2024) apply their correction factor to the DR25 radii, which for b come from the smeared linear-ephemeris transit, and use a hotter, smaller primary; their two-star fit has a single resolved contrast (ΔK′) besides the unresolved photometry. The archive masses (b 7.5, c 34.5, d 2.3 M⊕) come from a
mass–radius relation and should not be used.

## 4. Dynamical model

**Setup.** Star plus b, c and an unseen X, coplanar and edge-on (the fit changes little up to ~30° of mutual
inclination of X; ~2° suffices for X not to transit); d is neglected (tested below: it does not matter). Transit times from TTVFast (Deck et al. 2014);
15 free parameters (period, reference transit time, √e cos ω, √e sin ω and mass of each planet). Mass priors: b
1–60 M⊕, c 10–300 M⊕. Fits used M* = 1.1 M☉; TTVs constrain m/M*, so masses scale with M* (×1.13 for 1.24 M☉).

**Grid.** 230 starting periods of X from 8 to 110 d × 4 phases × 2 masses = 1840 least-squares fits, each checked with
MEGNO over 10⁵ orbits of b (REBOUND, Rein & Liu 2012; WHFast, Rein & Tamayo 2015; MEGNO, Cincotta & Simó 2000). Only
12% of all fits are stable (Figure 3, `fig3_grid.pdf`).

| Solution (M* = 1.1 M☉) | χ² (65 times) | MEGNO |
|---|---|---|
| b and c only | 86 600 | — |
| **X at 62.85 d, 1.07 M_J, e = 0.015** | **151.6** | 2.0 |
| X at 31.73 d, 28 M⊕, e = 0.19 | 172.2 | 1.85 (chaotic for m_b ≥ 8 M⊕) |
| X near 42 d (2:1 with b) | 194–212 | ≥ 2.2 or unstable |
| other periods 8–110 d | ≥ 200 | mostly unstable |

**MCMC.** emcee (Foreman-Mackey et al. 2013); 64 walkers; a free scaling f of the timing errors; a prior linking the
circular-orbit density from b's transit (0.353 ρ☉) to the stellar density through ((1 + e sin ω)/√(1 − e²))³. A first
run (122 000 steps) set this ratio to 1.0 ± 0.22 by mistake (the isochrone density of Fulton & Petigura, 0.35, is in
g cm⁻³, i.e. 0.25 ρ☉). The rerun uses 1.2 ± 0.25 (0.30 ρ☉ from c, 0.25 from the isochrones), starts from the end of the
first chain and runs 300 000 steps; the second half is kept. The two runs agree to well within the errors (e_b = 0.196 in
both), so e_b is set by the data, not the prior; the implied ratio, 1.44, is within 1σ of the corrected prior. The
earlier "tension" between e_b and b's transit duration came from the wrong density.

| Parameter (M* = 1.1 M☉) | Median (68%) | Regular subset (85 of 400) |
|---|---|---|
| P_X | 62.82 ± 0.03 d | 62.80 (62.78–62.83) |
| m_X sin i | 1.15 (0.93–1.42) M_J | 1.09 (0.98–1.26) |
| e_X | 0.013 ± 0.003 | 0.012 |
| e_b, ω_b | 0.196 ± 0.02, 33° ± 8° | 0.196 |
| e_c | 0.009 (0.003–0.018) | — |
| m_b | 15 (5–33) M⊕ (prior-dominated) | 9 (5–15) |
| m_c | 103 (69–136) M⊕ | 79 (66–107) |
| f | 1.64 (1.49–1.80) | — |
| K from X | 55 (45–67) m/s | 52 (47–60) |

For M* = 1.24 M☉: m_X ≈ 1.30 (1.04–1.60) M_J and K ≈ 57 (47–70) m/s (masses ∝ M*, K ∝ M*^{1/3}). The chain is not
formally converged: acceptance is 2%, and the autocorrelation time keeps growing with the chain (32 700 steps at the
end). The likelihood is smooth on small scales but the good region is a thin, strongly curved surface: on the straight
line between two good walkers ln L falls from −63 to −449 and recovers, so the straight-line proposals of the stretch
and differential-evolution moves are almost always rejected (the latter accepted none). The chain is also truncated:
it used a uniform prior on √e cos ω and √e sin ω within ±0.4, and a quarter of the samples have √e_b cos ω_b > 0.39.
The table above is therefore too narrow towards low m_X and high e_b; the profile likelihood below replaces it for
the mass of X. Figure 5 (`fig5_corner.pdf`, `scripts/kepler603_corner.py`) shows the posterior. The main degeneracy is between the mass of X and the eccentricity of b (r = −0.91): a heavier X needs a less eccentric b. The mass of c correlates with P_X and e_X (r = 0.72 and 0.75). The lumpy contours reflect the incomplete mixing. The timing errors
are underestimated by ~1.6× (red noise or spots; the neglected d is not the cause, see below).

**Profile likelihood of the mass of X.** We fixed m_X on a grid of 30–700 M⊕ (and, separately, √e_b cos ω_b on
0.24–0.70) and re-optimised the other 14 parameters with the MCMC likelihood at f = 1 plus the density prior, with
√e_b cos ω_b and √e_b sin ω_b free within ±0.8 (`scripts/kepler603_profile.py`, `profile_summary.json`). Each step
starts from the previous one, so the curve is an upper envelope of the true profile; we use the lower envelope of the
two scans and convert Δχ² with the error factor f = 1.64 (Δχ²/f² = 1 and 4 for 68% and 95%). The minimum
(χ² = 152.3) is the MCMC solution, m_X = 353 M⊕ for M* = 1.1 M☉, i.e. 1.25 M_J for M* = 1.24 M☉, with e_b = 0.20 and
√e_b cos ω_b = 0.38–0.40, just inside the old bound. The 68% range is 0.91–1.71 M_J and the 95% range 0.50–2.14 M_J
(M* = 1.24 M☉); P_X stays within 62.77–62.92 d over the 68% range (the MCMC's ±0.03 d is too narrow). Along the low-mass side e_b grows (0.23 at 0.85 M_J, 0.29 at 0.47 M_J, 0.34 at 0.31 M_J, M* = 1.1 M☉)
while ω_b turns from 26° to 13° and P_X moves from 62.85 to 62.97 d. This is the same ridge as the m_X–e_b correlation
of Fig. 5 (r = −0.91), continued past the bound; the "e_b ≈ 0.32, 0.63 M_J" family of the planet-d test lies on it
at Δχ²/f² ≈ 2. Below ~80 M⊕ the optimiser jumps to e_b = 0.56–0.67 and Δχ²/f² ≥ 5.5. Most profile points away
from the minimum are chaotic (MEGNO 90–270 over ~6000 yr), as are about four in five MCMC samples (below).
The RV semi-amplitude scales with m_X, so the 68% range of K becomes ~40–75 m/s.

**Global search with nested sampling.** To look for solutions outside the region the MCMC started from, we ran
dynesty (Speagle 2020; random-slice sampling, 1500 live points) with the same likelihood, √e_b cos ω_b and √e_b sin ω_b
within ±0.8, and T0_b within one period (`scripts/kepler603_nested.py`). Three runs (the full P_X range of the MCMC,
60.96–64.73 d, and its two halves split at 63.4 d; 16–32 million likelihood calls each) found three eccentric families
that the MCMC could not reach: e_b ≈ 0.62, ω_b ≈ −15°, m_X ≈ 34 M⊕ at P_X = 64.0 d (best ln L = −69.3); e_b ≈ 0.69,
ω_b ≈ −154°, m_X ≈ 27 M⊕ at 64.1 d (−74.4); and e_b ≈ 0.42, ω_b ≈ 5°, m_X ≈ 47 M⊕ at 62.9 d (−80.5). All fit worse
than the MCMC solution (ln L = −60.9) and need larger error factors (f = 2.1–3.0). None of the three runs found the
MCMC solution itself, although it lies inside their prior: its peak is too thin for 1500 live points in 16
dimensions, so the nested-sampling evidences (ln Z = −163.3, −142.9, −171.0) do not measure the relative weight of
the families and we do not use them. Instead we integrated 8 random samples of each eccentric family with IAS15
(Rein & Spiegel 2015) for up to 10⁵ yr, stopping when a planet passes 10 au, reaches e > 0.95 or changes its
semi-major axis by more than 20% (`scripts/kepler603_highe_stability.py`). All 16 samples of the two families at 64 d break up within 400–12 000 yr
(c is pumped to e = 0.3–0.96, b's orbit changes, or a planet is ejected). Of the e_b ≈ 0.42 family at 62.9 d, 5 of 8
break up within 2700–11 000 yr and 3 survive 10⁵ yr with MEGNO ≈ 3100–3900. The two 64-d families are therefore not
viable; the 62.9-d one is not excluded by stability alone, but it fits much worse (Δln L = 19.6, with errors inflated
3.0× instead of 1.6×). The low-eccentricity MCMC solution remains the best fit and the only family whose samples are
known to survive for Myr.

**Planet d.** The model leaves out d (6.21 d, ~2 R⊕). Adding it on a circular, coplanar orbit with 2–15 M⊕ (`scripts/kepler603_planet_d.py`, `planet_d_test.json`) and refitting b, c and X with the MCMC likelihood (density prior included) changes χ² by less than 0.6 and leaves the solution in place (P_X = 62.85–62.88 d, m_X = 1.11–1.18 M_J for M* = 1.1 M☉, e_b = 0.19–0.22), also when the fit starts from a different family (e_b ≈ 0.32, m_X ≈ 0.63 M_J) that appears as a separate minimum only when a straight line per planet is removed on top of the free periods (with the MCMC likelihood it is a point on the m_X–e_b ridge, see the profile above). The TTVs that b, c and X induce on d are ~0.8 min (semi-amplitude), far below what grouped timing of the 210-ppm transits of d can reach.

**Stability.** 21% of 400 posterior samples are regular (MEGNO over ~6000 yr); the regular fraction is 32–45% for
m_b = 1–20 M⊕ and 2% for 20–60 M⊕. Chaos does not mean break-up: we integrated 16 regular and 16 chaotic
posterior samples (drawn at random; m_b = 1.6–48 M⊕) for 10⁸ orbits of b (5.8 Myr) each, stopping at a b–X approach
closer than 3 mutual Hill radii or an ejection. All 32 survived. The largest eccentricities reached were 0.26 (b),
0.06 (X) and 0.09 (c) for the regular samples and 0.28, 0.09 and 0.18 for the chaotic ones. Earlier integrations of
the best solution gave the same picture (5.8 Myr for m_b = 15 and 25 M⊕). The system is chaotic but long-lived over
the posterior; Gyr stability is not demonstrated.

## 5. Predictions

1. **Radial velocities:** K ≈ 55 m/s (68% range ~40–75 from the mass profile) for M* = 1.24 M☉ with P = 62.8 d; the 31.7-d alternative gives ~5 m/s. At
   V ≈ 15 this is within reach of HARPS-N or HIRES in one season. Existing APOGEE RVs (25 visits over 263 d, Cañas
   et al. 2023; DR17 scatter 0.25 km/s, errors 0.12 km/s) are too imprecise to test it. The companion (~9% of the optical light) slightly
   lowers the measured K.
2. **Transits of c** (BKJD = BJD_TDB − 2454833; MCMC median and 68% range; Figure 4, `fig4_forecast_v2.pdf`):

| Date (≈) | Linear ephemeris | N-body, all samples | N-body, regular samples |
|---|---|---|---|
| 2027-03-11 | 6641.96 | 6643.16 (6641.26–6644.50) | 6643.86 (6642.23–6644.97) |
| 2027-07-17 | 6769.87 | 6770.91 (6769.04–6772.30) | 6771.71 (6770.07–6772.78) |
| 2027-11-22 | 6897.78 | 6898.67 (6896.77–6900.09) | 6899.50 (6897.90–6900.58) |
| 2028-03-28 | 7025.69 | 7026.42 (7024.47–7027.87) | 7027.28 (7025.73–7028.38) |

   The model puts the transits ~1 d (regular samples ~1.7 d) after the linear ephemeris, but the 68% ranges span
   ~3 d, so an observing window should cover about −1 to +3 d. These ranges come from the truncated MCMC and are
   likely somewhat too narrow (lighter X with more eccentric b are missing).

   0.39% deep, 14.6 h long; one new time would shrink the model sharply.
3. TESS (sectors 74, 75, 81, 82; 2-min cadence) covers one transit of c (sector 74) at ~2000 ppm noise per transit
   window and cannot time it; b's transits have S/N ~0.5 each.
4. Gaia: X moves the star by ~0.2 μas, far below Gaia's reach; the elevated RUWE comes from the stellar companion.

## 6. Conclusions

The TTVs of Kepler-603 b and c are best explained by a non-transiting ~1.25 M_J (0.9–1.7 M_J) planet at 62.8 d near the 3:1 and
2:1 resonances with b and c. b is a ~4.5 R⊕ sub-Saturn on an eccentric orbit, c a ~10 R⊕ giant. The solution is
testable with RVs (~57 m/s) and with one new transit of c.

## Reproducibility

Code: `scripts/run_sample.py`, `fit_ttv_transit.py`, `kepler603_ttv.py`, `kepler603_dynamics.py`,
`kepler603_solutions.py`, `kepler603_mcmc.py`, `kepler603_corner.py`, `kepler603_planet_d.py`, `kepler603_profile.py`,
`kepler603_nested.py`, `kepler603_highe_stability.py`, `kepler603_inclination.py`, `kepler603_longterm.py`, `kepler603_longterm_posterior.py`,
`results/kepler603/tess_c_scan.py`. Numbers: `results/kepler603/REPORT.md`, `mcmc_summary.json`, `dynamics_solutions.csv`.

## References (checked 10 Dec 2026)

- Ballard, S., et al. 2011, ApJ, 743, 200 (arXiv:1109.1561)
- Bovaird, T., Lineweaver, C. H., & Jacobsen, S. K. 2015, MNRAS, 448, 3608 (arXiv:1412.6230)
- Cañas, C. I., et al. 2023, ApJS, 265, 50 (arXiv:2302.07713)
- Berger, T. A., et al. 2018, ApJ, 866, 99 (arXiv:1805.00231)
- Cincotta, P. M., & Simó, C. 2000, A&AS, 147, 205
- Deck, K. M., Agol, E., Holman, M. J., & Nesvorný, D. 2014, ApJ, 787, 132 (arXiv:1403.1895)
- Ford, E. B., et al. 2012, ApJ, 756, 185 (arXiv:1201.1892)
- Foreman-Mackey, D., et al. 2013, PASP, 125, 306 (arXiv:1202.3665)
- Fulton, B. J., & Petigura, E. A. 2018, AJ, 156, 264 (arXiv:1805.01453)
- Furlan, E., et al. 2017, AJ, 153, 71 (arXiv:1612.02392)
- Holczer, T., et al. 2015, ApJ, 807, 170 (arXiv:1504.04028)
- Holczer, T., et al. 2016, ApJS, 225, 9 (arXiv:1606.01744)
- Jontof-Hutter, D., Dalba, P. A., & Livingston, J. H. 2022, AJ, 164, 42 (arXiv:2207.08917)
- Kane, M., et al. 2019, AJ, 157, 171 (arXiv:1903.02336)
- Leleu, A., et al. 2021, A&A, 655, A66 (arXiv:2111.06825)
- Lithwick, Y., Xie, J., & Wu, Y. 2012, ApJ, 761, 122 (arXiv:1207.4192)
- Mazeh, T., et al. 2013, ApJS, 208, 16 (arXiv:1301.5499)
- Morton, T. D., et al. 2016, ApJ, 822, 86 (arXiv:1605.02825)
- Nesvorný, D., et al. 2012, Science, 336, 1133 (arXiv:1208.0942)
- Ofir, A., & Dreizler, S. 2013, A&A, 555, A58 (arXiv:1206.5347)
- Ofir, A., et al. 2018, ApJS, 234, 9 (arXiv:1710.10930)
- Rein, H., & Liu, S.-F. 2012, A&A, 537, A128 (arXiv:1110.4876)
- Rein, H., & Spiegel, D. S. 2015, MNRAS, 446, 1424 (arXiv:1409.4779)
- Rein, H., & Tamayo, D. 2015, MNRAS, 452, 376 (arXiv:1506.01084)
- Speagle, J. S. 2020, MNRAS, 493, 3132 (arXiv:1904.02180)
- Steffen, J. H., et al. 2012, ApJ, 756, 186 (arXiv:1201.1873)
- Sullivan, K., et al. 2024, AJ, 168, 129 (arXiv:2406.17648), "Revising Properties of Planet–Host Binary Systems. IV."
- Wu, D.-H., Rice, M., & Wang, S. 2023, AJ, 165, 171 (arXiv:2302.12778)

Not cited: Hadden & Lithwick 2017 and Gajdoš et al. 2019 do not include Kepler-603 in their TTV tables.

## To do before submission

- Done 11 Dec: MCMC rerun with the corrected density prior (300 000 steps), Sect. 4–5 updated.
- Done 12 Dec: nested sampling (3 runs) finds only eccentric, worse-fitting, mostly short-lived families; it misses the thin
  best-fit peak, so it cannot give a converged posterior either. The MCMC was truncated at √e_b cos ω_b = 0.4; the mass
  of X now comes from a profile likelihood (68% 0.91–1.71 M_J). Still open: a posterior sampler that follows the
  curved m_X–e_b ridge (e.g. a reparametrisation along it, or an MCMC restarted with the ±0.8 bound and local
  proposals), and the c forecast and Fig. 5 from that posterior.
- Done 11 Dec: Sullivan et al. 2024 numbers for KOI-564 read from their VizieR tables (J/AJ/168/129: sample, table3, table5) and added to Sect. 3. Still open: an ADS full-text search for "KOI-564"/"Kepler-603".
- Done 11 Dec: planet d (2–15 M⊕) does not change the solution (Δχ² < 0.6); its own TTVs (~0.8 min) are unmeasurable.
- Gyr-scale integrations of a few posterior samples (heavy; low CPU load only).
- Figures 1–4 drafted (`scripts/kepler603_figures.py`); Fig. 4 redrawn from the corrected MCMC (`fig4_forecast_v2`); corner plot added (Fig. 5, `fig5_corner`).
- Venue: AJ / MNRAS paper, or RNAAS for the prediction alone.
