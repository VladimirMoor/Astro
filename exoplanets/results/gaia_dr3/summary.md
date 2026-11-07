# Gaia DR3: what it says about our targets

*Made by `scripts/gaia_dr4_fetch.py` on 2026-11-07.*

## KIC 9775416 (candidate)

single transit 1054.80 BKJD, 612 ppm, 15.5 h. Gaia DR3 2128172650403721344 -> Gaia DR3 2128172650403721344.

- gaia_source: phot_g_mean_mag = 12.9, parallax = 1.84, ruwe = 1.04, astrometric_excess_noise = 0.0904, astrometric_excess_noise_sig = 10.1, ipd_frac_multi_peak = 0, radial_velocity = -63.3, non_single_star = 0
- astrophysical_parameters: 1 rows

## KIC 10556420 (candidate)

single transit 756.24 BKJD, 338 ppm, 6.9 h. Gaia DR3 2085714875763753600 -> Gaia DR3 2085714875763753600.

- gaia_source: phot_g_mean_mag = 11.3, parallax = 5.4, ruwe = 0.736, astrometric_excess_noise = 0.0816, astrometric_excess_noise_sig = 8.96, ipd_frac_multi_peak = 0, radial_velocity = -11.6, rv_chisq_pvalue = 0.612, rv_amplitude_robust = 6.33, non_single_star = 0
- RV constant by the Gaia criterion (p 0.61, gof -0.3, 16 transits, amplitude 6.3 km/s, RV error 0.53 km/s)
- astrophysical_parameters: 1 rows

## KIC 5446504 (weak candidate)

single transit 863.86 BKJD. Gaia DR3 2101506027399299328 -> Gaia DR3 2101506027399299328.

- gaia_source: phot_g_mean_mag = 12.3, parallax = 2.5, ruwe = 0.914, astrometric_excess_noise = 0.0418, astrometric_excess_noise_sig = 2.6, ipd_frac_multi_peak = 0, radial_velocity = -3.64, rv_chisq_pvalue = 0.305, rv_amplitude_robust = 16, non_single_star = 0
- RV constant by the Gaia criterion (p 0.3, gof 0.3, 24 transits, amplitude 16.0 km/s, RV error 1.75 km/s)
- astrophysical_parameters: 1 rows

## KIC 4041744 (weak candidate)

single transit 847.37 BKJD. Gaia DR3 2100388098948677504 -> Gaia DR3 2100388098948677504.

- gaia_source: phot_g_mean_mag = 11.9, parallax = 2.23, ruwe = 1.08, astrometric_excess_noise = 0.107, astrometric_excess_noise_sig = 17.8, ipd_frac_multi_peak = 0, radial_velocity = -19.7, rv_chisq_pvalue = 0, rv_amplitude_robust = 28.5, non_single_star = 0
- **RV variable** by the Gaia criterion (p 0, gof 17.1, 28 transits, amplitude 28.5 km/s, RV error 1.92 km/s)
- astrophysical_parameters: 1 rows

## KIC 9456357 (weak candidate)

single transit 1411.17 BKJD. Gaia DR3 2130268530024562304 -> Gaia DR3 2130268530024562304.

- gaia_source: phot_g_mean_mag = 12.9, parallax = 1.44, ruwe = 0.986, astrometric_excess_noise = 0.0835, astrometric_excess_noise_sig = 7.67, ipd_frac_multi_peak = 0, radial_velocity = -7.71, non_single_star = 0
- astrophysical_parameters: 1 rows

## KIC 5951458 (control)

Kepler-456: single transit, companion > 30 M_Jup (Dalba et al. 2024). Gaia DR3 2102202464934586752 -> Gaia DR3 2102202464934586752.

- gaia_source: phot_g_mean_mag = 12.7, parallax = 1.4, ruwe = 1.4, astrometric_excess_noise = 0.118, astrometric_excess_noise_sig = 17.6, ipd_frac_multi_peak = 0, radial_velocity = -25, non_single_star = 0
- astrophysical_parameters: 1 rows

## KIC 3346436 (eclipsing)

single eclipse 996.33 BKJD, stellar companion (Kawahara & Masuda 2019). Gaia DR3 2051945850018200448 -> Gaia DR3 2051945850018200448.

- gaia_source: phot_g_mean_mag = 12.3, parallax = 1.27, ruwe = 1.07, astrometric_excess_noise = 0.0819, astrometric_excess_noise_sig = 9.09, ipd_frac_multi_peak = 1, radial_velocity = -7.81, rv_chisq_pvalue = 0.000509, rv_amplitude_robust = 19.8, non_single_star = 0
- RV constant by the Gaia criterion (p 0.00051, gof 2.8, 13 transits, amplitude 19.8 km/s, RV error 2.38 km/s)
- astrophysical_parameters: 1 rows

## KIC 10473003 (eclipsing)

two eclipses 641.6 d apart, not in Villanova. Gaia DR3 2128489172314550016 -> Gaia DR3 2128489172314550016.

- gaia_source: phot_g_mean_mag = 12.4, parallax = 0.983, ruwe = 0.971, astrometric_excess_noise = 0.0491, astrometric_excess_noise_sig = 3.35, ipd_frac_multi_peak = 0, radial_velocity = -3.62, rv_chisq_pvalue = 0.0965, rv_amplitude_robust = 13.7, non_single_star = 0
- RV constant by the Gaia criterion (p 0.097, gof 1.0, 10 transits, amplitude 13.7 km/s, RV error 1.88 km/s)
- astrophysical_parameters: 1 rows

## How to read it

- A non-single-star orbit or acceleration, or RV epochs far from constant: a massive companion (brown dwarf or star). For a single-transit candidate this would make it not a planet, or show a third body.
- Nothing: no companion above the Gaia limit (roughly a few Jupiter masses at ~1 AU for KIC 10556420 at 185 pc, a low-mass star for KIC 9775416 at 545 pc); the planet explanation stays.
- Epoch photometry is too sparse and too noisy (~1 mmag per transit) to catch a 300-600 ppm transit; look at it only for a deep eclipse (KIC 3346436, KIC 10473003).
- The control Kepler-456 (companion > 30 M_Jup) shows what a detection looks like at this distance.
