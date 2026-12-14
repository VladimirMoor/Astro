*Черновик препринта, версия 2 (14.12.2026). Локальный файл: никуда не отправлялся и не рецензировался. Все числа
взяты из [REPORT.md](REPORT.md) (разделы 18–18ш) и скриптов `scripts/40–66`; номера разделов отчёта даны в квадратных
скобках, перед отправкой их нужно убрать. Список литературы сверен по arXiv API 14.12.2026; журнальные выходные
данные, помеченные «(check)», взяты по памяти.*

# Bondi accretion onto mirror stars closes the Gaia window for kinetically mixed mirror nuggets

**Author list to be decided**

## Abstract

Mirror stars, made of a hidden copy of the Standard Model, capture ordinary matter, which settles at their centres
as a "nugget". If the two sectors are coupled by photon kinetic mixing ε, the nugget is heated by the mirror plasma
and shines. Published estimates count only ordinary atoms that hit the nugget directly, which gives nugget masses of
10¹⁶–10²³ g. The interstellar medium, however, is a fluid, and to ordinary gas a mirror star is a bare stellar
mass with no wind, radiation pressure or magnetic field. It must therefore accrete by Bondi–Hoyle–Lyttleton. This
raises the nugget mass, independently of ε, to ~6×10²⁷ g for disk kinematics and ~5×10²³ g for halo kinematics
after 10 Gyr.

We compute the nugget heating in the first Born approximation, which is exact to O(ε²). The calculation includes
three ingredients absent from the published rate:
- mirror-electron channels;
- screening by the mirror plasma;
- the nugget's own ionisation.

We re-solve the nugget structure with this heating and molecular opacities, and compare with the Gaia DR4 100 pc
sample. The fraction of dark matter in mirror stars is then limited to f < 1 for disk-like mirror stars from
ε ≈ 1.5×10⁻¹⁴ (dilute mirror cores) down to 1.1×10⁻¹⁶ (dense cores), and for halo-like mirror stars from
ε ≈ 7×10⁻¹³ down to 6×10⁻¹⁵. In both cases the limit holds up to at least ε = 10⁻⁸. Above ε ~ 10⁻¹³ the nuggets
saturate into hot compact objects between the main sequence and the white-dwarf sequence, and f ≲ 4×10⁻³
(f < 0.1 for the most degenerate mirror cores).

The result survives the following checks:
- photo-ionisation feedback on the accretion;
- a thick dark disk;
- discrete molecular clouds;
- the mirror-star mass function;
- the angular momentum of the captured gas;
- a self-consistent stellar model with a central heat sink;
- degenerate mirror cores;
- an object-by-object inspection of all 4139 Gaia sources in the region where saturated nuggets would lie, including
  all Roman data in MAST.

Nuggets inside mirror white dwarfs extend the sensitivity down to ε ~ 10⁻¹⁷.

## 1. Introduction

Mirror dark matter (a complete, unbroken copy of the Standard Model) can form compact objects. A sub-dominant
fraction f of dark matter in mirror stars is not excluded by gravitational data. The portal that makes mirror stars
visible is photon kinetic mixing ε, which gives every pair of ordinary and mirror charges an interaction ε times
Coulomb.

Ordinary matter captured by a mirror star sinks to its centre. Collisions with the hot mirror plasma heat it, and
it radiates as a faint "nugget" (Curtin & Setford 2020a,b). Armstrong et al. (2023) and Cabral et al. (2026)
computed the nugget atmospheres and the Gaia signal. The nugget mass in these works comes from atoms that hit the
nugget directly: geometric capture (~10¹⁶ g per Gyr) or ballistic gravitational focusing (~10²² g per 10⁸ yr). The
resulting photometry leaves a wide window in ε open in Gaia.

We point out that the capture of interstellar gas is a fluid-dynamical problem (Section 2). We then follow the
consequences through:
- photometry (Section 3);
- the heating rate (Section 4);
- the Gaia limits (Section 5);
- the saturated regime with a stellar model (Section 6);
- loopholes (Section 7);
- the source-by-source check (Section 8);
- degenerate mirror stars (Section 9).

## 2. Bondi accretion of interstellar gas [18, 18а, 18е–18и, 18п]

A mass M moving at u through gas with sound speed c_s gathers it from the accretion radius
R_acc = 2GM/(u² + c_s²) ≈ 2 au (u = 30 km/s) at the rate

Ṁ = 4πλG²M²ρ/(u² + c_s²)^{3/2}.

For an ordinary star this is quenched by its wind and radiation. A mirror star has only gravity in our sector. The
gas loses its transverse momentum on the accretion line, falls to the centre of the potential, cools and stays.
This is ε-independent.

Interstellar phases are taken from Ferrière (2001):
- molecular clouds, cold neutral medium, warm ionised and hot phases behave as fluids on the scale R_acc;
- the warm neutral medium (mean free path ≫ R_acc) contributes only ballistic capture.

| per Gyr, 1 M☉ | Bondi–Hoyle–Lyttleton | ballistic (Cabral et al.) |
|---|---|---|
| disk kinematics (u = 30 km/s) | 5.8×10²⁶ g (63% molecular clouds, 32% CNM) | 2.4×10²³ g |
| halo kinematics (u = 250 km/s, 5% of time in the gas layer) | 5.0×10²² g | 1.5×10²¹ g |

The mass grows as M². Possible obstacles were checked and do not change the limits:
- **Angular momentum.** Density gradients circularise the gas at ≲ 50 R☉, and it drains in ≤ 1 Gyr even for
  α = 10⁻⁶.
- **Discrete clouds.** A star crosses 11–20 molecular clouds in 10 Gyr; the resulting ±0.6 dex mass scatter leaves
  the limits unchanged.
- **Thick dark disk.** With σ_z up to 130 km/s, the thick ionised layers still give ~10²⁴ g.

The infalling gas reaches ~1300 km/s at the centre (|Φ_c| = 4.4 GM/R for an n = 3 polytrope) and shocks to
(2–3)×10⁷ K. Inside a molecular cloud this gives L_X ~ 10²⁸ erg/s for a 1 M☉ dark star, independently of ε. This is
~10 times below the eRASS:3 flux limit for the nearby clouds (Ophiuchus, Lupus, Chamaeleon, CrA, Orion).

## 3. Nugget photometry [18, 18б, 18т, 18х]

Bondi masses lie above the published model grid. We therefore:
- fit an emulator log T_eff(log M, log L, log ρ_core) to the 1233 models of Cabral et al. (rms 0.028 dex;
  extrapolation over 2 dex in mass tested at 0.025 dex);
- write an independent structure solver from their equations, which reproduces their models (R 0.035 dex,
  T 0.017 dex) and the emulator up to 10²⁸ g (≤ 0.06 dex).

Below 5000 K we use the analytic Rosseland fit of Freedman et al. (2014). With it the direct models agree with the
emulator to 0.016 dex, including the faintest nuggets near the thresholds (10⁻⁶–10⁻⁵ L☉: 0.013 dex rms). Photometry
uses blackbody spectra through the Gaia passbands.

## 4. Heating from first principles [18л–18о, 18р, 18ц, 18ш]

The published rate, 0.45 ε² W per ordinary H atom × (ρ_core/ρ☉) √(1.5×10⁷ K/T), is the nucleus–nucleus channel:
mirror ions on ordinary atoms screened at a₀. Since the coupling is ε × Coulomb, the first Born approximation is
exact to O(ε²). The energy-transfer rate to one H atom from mirror species j is

Γ_j = ε² n_j ⟨4π e⁴ Z_j² /(m_T v) ∫ dq/q W_j(q)⟩,

with every form factor and screening factor collected in W_j ≤ 1. We include:
- **N** — the nuclear channel with the exact H form factor; it reproduces the published rate to 7%;
- **E_b** — mirror electrons on the bound electron (Bethe sum rule; full energy transfer allowed, as the particles
  are distinguishable);
- **I** — mirror nuclei on free ordinary electrons in the ionised parts of the nugget;
- **D(q)** — screening of the projectile by the mirror plasma, missing in the published rate; dynamic screening
  through the plasma dielectric function agrees with the static electron-only form to 1–6%;
- **S** — Pauli blocking of degenerate mirror electrons.

Enhancement over the published rate for a neutral nugget:

| ρ_core/ρ☉ | 0.01 | 0.1 | 1 | 10 | 100 |
|---|---|---|---|---|---|
| K | 20 | 14 | 7.1 | 2.0 | 0.74 |

The heavy nuggets are partly ionised inside. Re-solving their structure with the heating distributed layer by layer
gives effective enhancements of 0.8–48 at the thresholds; the layered solution changes the thresholds by ≤ 7%. Because
ε enters only through ε²K, the thresholds move down by √K.

Internal checks:
- the common prefactor reproduces the NIST ESTAR electron stopping power of hydrogen to 0.04%;
- the q-integrals agree with adaptive quadrature to 10⁻⁵;
- replacing the single mean excitation energy by the exact dipole oscillator-strength spectrum of hydrogen
  (I = 14.991 eV) changes K by < 0.6%.

## 5. Gaia limits [18, 18о, 18х, 18ц]

We count Gaia DR4 sources within 100 pc in a window of (BP−RP, M_G) around each model, using the completeness-
corrected volume and a 95% Poisson upper limit. Figure 1 shows the result.

![Fig. 1](figures/preprint_limits.png)

*Figure 1. 95% upper limit on the fraction f of dark matter in mirror stars versus ε, for Bondi nugget masses after
10 Gyr. Dashed: published heating rate. Solid: Born-approximation heating with the nugget's ionisation and its
structure re-solved. Colour: mirror-core density.*

Smallest ε above which f < 1:

| ρ_core/ρ☉ | 0.01 | 0.1 | 1 | 10 | 100 |
|---|---|---|---|---|---|
| disk, published heating | 1.0×10⁻¹³ | 1.8×10⁻¹⁴ | 3.2×10⁻¹⁵ | 5.6×10⁻¹⁶ | 1.0×10⁻¹⁶ |
| disk, this work | 1.5×10⁻¹⁴ | 3.7×10⁻¹⁵ | 1.0×10⁻¹⁵ | 3.5×10⁻¹⁶ | 1.1×10⁻¹⁶ |
| halo, published heating | 3.2×10⁻¹² | 1.0×10⁻¹² | 1.8×10⁻¹³ | 3.2×10⁻¹⁴ | 1.0×10⁻¹⁴ |
| halo, this work | 7.0×10⁻¹³ | 1.5×10⁻¹³ | 2.7×10⁻¹⁴ | 7.9×10⁻¹⁵ | 5.6×10⁻¹⁵ |

There is no upper end up to ε = 10⁻⁸.

Above ε ~ 10⁻¹³ the nugget's heating demand exceeds what the star can supply, and the nugget is saturated: a hot
(9 000–75 000 K), compact (0.006–0.4 R☉) object with M_G ≈ 5–10, in the sparsely populated gap between the main
sequence and the white dwarfs. There f < 10⁻⁴–4×10⁻³, except for degenerate cores (disk ρ_core = 100, halo
ρ_core = 10), where electron conduction limits the supply and f < 0.07–0.09. For f = 1 the 100 pc sample would contain ~4×10⁴ such objects.

The exclusion holds even if the true accretion rate is 10³–10¹³ times below Bondi (depending on ε and ρ_core). For
the full mass function of mirror stars (0.1–1 M☉) the limits are the same, the largest contribution coming from
0.4 M☉ stars.

Photo-ionisation feedback was tested with the Park & Ricotti radiation-regulated models and a pessimistic static H II
model. The nugget mass drops by 0.1–1.9 dex, but the already ionised warm phase alone supplies 3×10²⁶ g, and no
threshold moves.

## 6. The saturated regime: a mirror star with a central heat sink [18б, 18д, 18у, 18ч]

The heat supply to a saturated nugget had been bracketed by two limits:
- radiative plus electron conduction into the nugget;
- a "thermostat", in which the core contracts and burns faster.

We now solve the star itself. We use our own ZAMS solver (shooting to a fitting point; ideal gas plus radiation;
H⁻ and Kramers opacity calibrated on the Sun to 5%; pp and CNO). The nugget, of radius r_n, removes L_sink from the
mirror matter inside it (Figure 2).

![Fig. 2](figures/preprint_heat_sink.png)

*Figure 2. A 1 M☉ mirror star with a central heat sink. Left: central mirror temperature. Right: the nugget strength
A (∝ ε² m_nugget) that a sink L_sink requires under the heating law L_sink = A ρ T^{-1/2}; a maximum means that
stronger nuggets have no steady state on that branch.*

- **Large nuggets (r_n ≳ 0.03 R☉).** The thermostat works. The star supplies 2–3 L☉ stably while its own surface
  luminosity changes by ~20%. The saturated nuggets of dilute cores (0.07–0.4 R☉) are in this regime.
- **Small nuggets.** They cool a pocket of mirror plasma around themselves (down to ~6×10⁵ K). The equilibria form
  an S-curve with hysteresis, and the supply is conduction-limited.
- **Back-reaction.** With the full exchange law ∝ (T′ − T_n)/(T′ + T_n)^{3/2}, a hot nugget (T_n ~ 10⁶ K) cuts the
  cold branch at ~0.3 L₀.
- **Lower mass.** A 0.4 M☉ star behaves in the same way.
- **Stellar lifetimes.** For sinks ≳ L₀, central (or shell) hydrogen burns out 2–6 times faster.

Both earlier brackets are therefore realised, and the limits, identical in both, stand. Nuggets at the thresholds
(≲ 10⁻⁴ L₀) leave the star unchanged.

## 7. Loopholes [18а, 18д–18з]

| loophole | test | outcome |
|---|---|---|
| ionisation of the inflow | Park & Ricotti; static H II | −0.1…−1.9 dex in mass; thresholds unchanged |
| dark disk thicker than the gas | σ_z up to 130 km/s | f < 1 for ε ≥ 3×10⁻¹² (ρ_core ≥ 0.1) |
| discrete molecular clouds | 11–20 crossings per star | ±0.6 dex scatter; limits unchanged |
| light mirror stars | mass function 0.1–1 M☉ | limits unchanged |
| degenerate mirror cores (ρ_core = 100) | electron conduction | f < 0.07–0.09 instead of < 0.01 |
| accretion suppressed more than for isolated black holes | margin | needs > 10³–10¹³ suppression |

## 8. Source-by-source check of the saturated region [18в, 18г, 18ф]

All 4139 Gaia DR4 sources (100 pc) in the region of saturated nuggets were classified. The 269 objects in the hot gap
are:
- 253 white dwarfs with spectra;
- one subdwarf;
- two cataclysmic variables;
- 12 binaries with corrupted astrometry;
- one unclassified source, Gaia DR3 4302247750933025024, which is an ordinary DA white dwarf by its HST/COS spectrum
  (Sahu et al. 2023): log g = 7.92, against 5.6–6.6 expected for a nugget.

All Roman data in MAST (730 603 records, ~175 deg², September–December 2026) cover 30 sources of the region. Of
these, 29 are white dwarfs with spectral types, including the Roman calibrators GD 71, LAWD 52 and EGGR 141; the
remaining one is a known binary. No candidate remains.

## 9. Mirror white dwarfs and giants [18к, 18л, 18с]

A nugget inside a mirror white dwarf drains the white dwarf's heat:
- for ε ≳ 10⁻¹⁴ in < 10⁸ yr, after which it is invisible;
- for ε ~ 10⁻¹⁷–10⁻¹⁴ it shines for Gyr.

The heating there proceeds through non-degenerate C/O nuclei (×1–6 over hydrogen). This gives f < 0.45 for disk
kinematics at ε = 10⁻¹⁷–10⁻¹⁴ in all variants, and f < 0.008 at best (ε = 10⁻¹⁶). Mirror red giants give
f ~ 0.02–0.1 only where stronger limits already exist.

## 10. Discussion

If mirror stars accrete interstellar gas as any other dark compact mass would, the Gaia window for kinetically mixed
mirror stars is closed:
- f < 1 from ε ~ 10⁻¹⁴…10⁻¹⁶ (disk) and 10⁻¹²…10⁻¹⁴ (halo) upward;
- in the cosmologically motivated range ε ~ 10⁻¹²…10⁻¹⁰, f ≲ 4×10⁻³ (< 0.1 for degenerate cores).

This is a limit, not a detection: the hypothesis predicts bright objects that are not there.

Testable predictions, should mirror stars nonetheless exist:
- nugget masses scattered as M² times the gas column crossed;
- interstellar composition;
- concentration towards the Galactic plane and molecular clouds;
- hot isolated objects with log g ≈ 5–6 in saturation;
- hard X-rays from infall inside clouds at ~10⁻¹⁶ erg/s/cm².

Main caveats:
- interstellar phases are order-of-magnitude values;
- two kinematic models;
- the nugget structure solver and composition were rebuilt from the published equations rather than taken from the
  authors' code;
- the heating calculation has been cross-checked internally but not by an independent code;
- our stellar solver is a homogeneous ZAMS model and is crude below ~0.5 M☉.

## References

- Armstrong I., Gurbuz B., Curtin D., Matzner C. D. 2023, arXiv:2311.18086.
- Berger M. J. et al., ESTAR: stopping power and range tables for electrons, NIST (physics.nist.gov).
- Bondi H. 1952, MNRAS 112, 195 (check).
- Bondi H., Hoyle F. 1944, MNRAS 104, 273 (check).
- Cabral F., Williamson S., Curtin D., Matzner C. D. 2026, arXiv:2604.00106.
- Chabrier G. 2003, PASP 115, 763 (check).
- Curtin D., Setford J. 2020a, arXiv:1909.04071 (Phys. Lett. B, check).
- Curtin D., Setford J. 2020b, arXiv:1909.04072 (JHEP, check).
- Ferrière K. M. 2001, Rev. Mod. Phys. 73, 1031 (check).
- Freedman R. S., Lustig-Yaeger J., Fortney J. J., Lupu R. E., Marley M. S., Lodders K. 2014, ApJS 214, 25,
  arXiv:1409.0026.
- Gaia Collaboration 2026, Gaia DR4 (reference to be added).
- Hoyle F., Lyttleton R. A. 1939, Proc. Camb. Phil. Soc. 35, 405 (check).
- ICRU Report 37, 1984, Stopping powers for electrons and positrons.
- Inokuti M. 1971, Rev. Mod. Phys. 43, 297 (check).
- Park K., Ricotti M. 2011, arXiv:1006.1302; 2012, ApJ 747, 9, arXiv:1110.4634; 2013, arXiv:1211.0542.
- Sahu S. et al. 2023, MNRAS 526, 5800, arXiv:2309.00239.
- Yakovlev D. G., Urpin V. A. 1980, Sov. Astron. 24, 303 (check).
