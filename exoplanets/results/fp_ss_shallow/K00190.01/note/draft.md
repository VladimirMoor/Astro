# KOI-190: the 270-day eclipse-timing signal comes from a ~0.1 M☉ star on a retrograde orbit, not light travel time

**Vladimir Moor** (Independent researcher; contact e-mail: [to be entered at submission])

*Draft v2, 11 December 2026. RNAAS format: abstract ≤ 150 words, ≤ 1500 words in total including title, headings,
caption and references, one figure (fig1.pdf). Author line decided 11 Dec 2026. Literature checked 10 Dec 2026 against
arXiv full texts, VizieR and the SIMBAD bibliography (34 references); NASA ADS not used. Reference metadata
(authors, DOIs, volumes) checked against the arXiv API on 11 Dec 2026.*

## Abstract

KOI-190 (KIC 5771719) is a diluted 12.26-d eclipsing binary, probably part of a hierarchical triple
(Santerne et al. 2012). Its eclipse times vary with a 270-d period and a ~5-min semi-amplitude. As light travel
time (LTTE) this needs a ≳1.3 M☉ third star, which would also shift the eclipses dynamically by ~90 min. A joint N-body and LTTE fit of 81 Kepler and 3 TESS timings finds instead a
0.10 ± 0.02 M☉ star on an e ≈ 0.23 orbit inclined by 150° ± 2° to the binary (retrograde). The signal is ~98%
dynamical. Prograde solutions are excluded by the constant Kepler eclipse depth and the unchanged TESS
eclipse duration.

## 1. Background

The timing variation is catalogued (Ford et al. 2011, 2012; Steffen et al. 2012); Mazeh et al. (2013) fit a
267 ± 22 d, 4.3-min cosine and attribute it, without a model, to light travel time. Szabó et al. (2013) dismissed it as a long-cadence stroboscopic artefact, but
that period would be 53 d, and the beat with the 16.7-d rotation (Lurie et al. 2017) is 46 d. Two SOPHIE spectra
(Santerne et al. 2012) give K = 14.19 km/s for the eclipsed star (m_B ≈ 0.17 M☉) and a second, fainter set of
lines not following the eclipses. Imaging resolves a probably bound companion at 0.19″ (ΔKp ≈ 1.3–1.7; Baranec et
al. 2016; Furlan et al. 2017; Atkinson et al. 2017; Hirsch et al. 2017). The star appears in the Kepler EB
catalogue (Kirk et al. 2016) but in no ETV or triple catalogue (Rappaport et al. 2013; Conroy et al. 2014;
Borkovits et al. 2015, 2016, 2025; Zasche et al. 2015).

## 2. Data

We timed 81 Kepler primary eclipses (long cadence, Q1–Q17; median error 0.93 min) with a fixed template
(k = 0.109, a/R = 14.9, b = 0.82), and the SPOC 2-min light curves of TESS sectors 74, 80 and 81 (2024) as one
group per sector (errors 6–10 min). The Kepler eclipse depth is constant (−1.0 ± 0.8% per 1000 d). The O−C is
uncorrelated with the local flux slope or level (p = 0.24, 0.44) and with the Kepler season (p = 0.19), so spots
and quarter-dependent systematics are not the cause.

## 3. Light travel time alone fails

A Keplerian LTTE orbit gives P₃ = 269.9 d, e₃ = 0.49, a₁₂ sin i = 0.58 au and a mass function of 0.36 M☉
(χ² = 306 for 84 points; 1419 for a linear ephemeris). For m_A ≈ 1.2 M☉ and m_B = 0.17 M☉ this needs
m₃ ≳ 1.3 M☉. At P₃/P₁ = 22 the dynamical ETV scale, (1/2π)(m₃/m_tot)P₁²/P₃(1 − e₃²)^(−3/2) (Borkovits et al.
2016), would then be ~90 min, nearly 20 times the observed amplitude.

## 4. Joint dynamical and light-time model

We integrate the three bodies with REBOUND (WHFast, Jacobi coordinates; Rein & Liu 2012; Rein & Tamayo 2015).
B starts on a circular, edge-on orbit; C has free mass, period, e, ω, mean anomaly, inclination and node. An
eclipse is the minimum of the sky-projected A–B separation, delayed by the light time of A, and a linear
ephemeris is removed. Timing errors are scaled by 1.64 (√(χ²_min/dof)) for red noise. The constant depth
enters as one extra datum: since the depth changes by 1.3% per 0.01 in b, the binary's sky inclination changed by
less than 0.05° (1σ) over the 1411-d Kepler span.

With m_A = 1 M☉, coplanar orbits reach χ² = 256 (m_C ≈ 0.2 M☉; 993 for 1.3 M☉). The best unconstrained solution (χ² = 195, i_mut = 34°) tilts the binary by 1.4°
during Kepler and is excluded by the depth. With the depth constraint two families remain, prograde
(i_mut = 35–38°) and retrograde (i_mut ≈ 150°), both with χ² ≈ 200–204 (Figure 1).

The prograde family tilts the binary by 1.6–2.1° by 2024. This would shift b by ~0.5 and make the TESS
eclipses ~1.4 times longer, or remove them. The stacked TESS eclipses keep the Kepler duration (ratio
0.90 ± 0.05; Δχ² = 74 against 1.4), which excludes this family.

An MCMC of the retrograde solution (emcee, Foreman-Mackey et al. 2013; 32 walkers × 6000 steps, autocorrelation
time 96 steps; m_A free with a 1.2 ± 0.2 M☉ prior) gives:
- m_C = 0.102 (+0.021/−0.018) M☉ (95%: 0.068–0.145), correlated with m_A (r = 0.78);
- P₃ = 269.9 ± 0.8 d, e₃ = 0.23 ± 0.04, a₃ = 0.94 ± 0.05 au;
- i_mut = 150° (+2.5/−2.1), sky inclination of the outer orbit 120° ± 2.5°;
- tilt of the binary by 2024 −0.1° ± 0.3°, consistent with TESS.

At the best fit (χ² = 202) the ETV semi-amplitude is 5.6 min: 5.5 min dynamical, ~0.4 min light time.
Against LTTE alone, Δχ² = 104 for two extra parameters (F ≈ 19, p ~ 10⁻⁷ after error scaling).

## 5. Discussion

The third body is a late-M dwarf near the hydrogen-burning limit (P(m_C < 0.075 M☉) = 6%). It gives < 0.1% of
the light, so the second set of SOPHIE lines belongs to another star. The most likely candidate is the K-type
companion at 0.19″ (~170 au at ~0.9 kpc), which also explains the Gaia DR3 RUWE of 37 (Gaia Collaboration 2023).
The system is therefore at least quadruple.

At P₃/P₁ = 22, dynamical ETVs dominate (Borkovits et al. 2016). A pure LTTE fit here overestimates the third mass
by an order of magnitude.

Two predictions follow:
- the systemic velocity of A+B varies with P₃ = 270 d and K = 2.2 ± 0.3 km/s;
- the eclipse duration drifts by only a few per cent per decade (tilt −0.1° ± 0.3° by 2024).

Caveats: m_A is not measured, and the binary orbit is taken as circular. The template k, a/R and b come from
a diluted light curve, but even a factor-two error in the depth-to-tilt conversion still excludes the prograde
family.

**Figure 1.** Top: eclipse O−C with the LTTE-only, coplanar and retrograde models. Bottom: χ² against m_C; the band
is the MCMC 68% interval.

## Data availability and AI disclosure

The 84 eclipse times with the model and the MCMC summary are public at https://skydex.org/koi-190-retrograde-third-star.
The code is available on request.

The analysis code, the figure script and a first draft of this text were produced with the AI assistant Claude
(Anthropic, model Claude Opus) under the author's direction; the author checked the data, results, references and
the final text and takes full responsibility for them.

## References

Atkinson, D., Baranec, C., Ziegler, C., Law, N., & Morton, T. 2017, AJ, 153, 25

Baranec, C., Ziegler, C., Law, N. M., Morton, T., Riddle, R., Atkinson, D., Schonhut, J., & Crepp, J. 2016, AJ, 152, 18

Borkovits, T., Rappaport, S., Hajdu, T., & Sztakovics, J. 2015, MNRAS, 448, 946

Borkovits, T., Hajdu, T., Sztakovics, J., Rappaport, S., Levine, A., Bíró, I. B., & Klagyivik, P. 2016, MNRAS, 455, 4136

Borkovits, T., Rappaport, S. A., Mitnyan, T., et al. 2025, A&A, 695, A209

Conroy, K. E., Prša, A., Stassun, K. G., Orosz, J. A., Fabrycky, D. C., & Welsh, W. F. 2014, AJ, 147, 45

Foreman-Mackey, D., Hogg, D. W., Lang, D., & Goodman, J. 2013, PASP, 125, 306

Ford, E. B., Rowe, J. F., Fabrycky, D. C., et al. 2011, ApJS, 197, 2

Ford, E. B., Ragozzine, D., Rowe, J. F., et al. 2012, ApJ, 756, 185

Furlan, E., Ciardi, D. R., Everett, M. E., et al. 2017, AJ, 153, 71

Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, A&A, 674, A1

Hirsch, L. A., Ciardi, D. R., Howard, A. W., et al. 2017, AJ, 153, 117

Kirk, B., Conroy, K., Prša, A., et al. 2016, AJ, 151, 68

Lurie, J. C., Vyhmeister, K., Hawley, S. L., et al. 2017, AJ, 154, 250

Mazeh, T., Nachmani, G., Holczer, T., et al. 2013, ApJS, 208, 16

Rappaport, S., Deck, K., Levine, A., Borkovits, T., Carter, J., El Mellah, I., Sanchis-Ojeda, R., & Kalomeni, B. 2013, ApJ, 768, 33

Rein, H., & Liu, S.-F. 2012, A&A, 537, A128

Rein, H., & Tamayo, D. 2015, MNRAS, 452, 376

Santerne, A., Díaz, R. F., Moutou, C., et al. 2012, A&A, 545, A76

Steffen, J. H., Ford, E. B., Rowe, J. F., et al. 2012, ApJ, 756, 186

Szabó, R., Szabó, Gy. M., Dálya, G., Simon, A. E., Hodosán, G., & Kiss, L. L. 2013, A&A, 553, A17

Zasche, P., Wolf, M., Kučáková, H., Vraštil, J., Juryšek, J., Mašek, M., & Jelínek, M. 2015, AJ, 149, 197
