# fuzzy-dm: solitonic cores in Milky Way dwarf spheroidals with Gaia DR4 proper motions

Test of fuzzy (ultralight boson) dark matter in Fornax, Sculptor, Draco and Ursa Minor. The test uses the
internal proper-motion dispersions measured from Gaia DR4 and the line-of-sight velocities of individual stars from
the literature. Proper motions break the mass–anisotropy degeneracy of line-of-sight-only Jeans models. That decides
whether a flat soliton core of the size predicted at m ~ 10⁻²²–10⁻²¹ eV fits these galaxies.

Context: del Pino et al. 2026 (arXiv:2612.13680, 8 Dec 2026) were the first to detect the internal PM dispersions
of these four galaxies in DR4. They did not model the dark matter. Their per-annulus profiles are not public yet, so
here the dispersions are measured independently from the DR4 GaiaSource bulk files, and global values are checked
against theirs.

Report (Russian): [REPORT.md](REPORT.md)

## Pipeline

| Step | Script | Output |
|---|---|---|
| DR4 sources within ~1° of each galaxy (bulk CDN, no archive) | `scripts/fetch_dr4.py` | `data/dr4/*.npz` (not tracked) |
| Internal PM dispersion: quality cuts, CMD selection, perspective removal, error model, member/field mixture, global and per annulus | `scripts/measure_pm.py` | `results/pm/*.json` |
| Line-of-sight dispersion profiles (Walker+2009 MMFS; Walker+2023 Hectochelle) | `scripts/measure_los.py` | `results/los/*.json` |
| Per-star arrays for the dynamical fit | `scripts/export_stars.py` | `results/stars/*.npz` |
| Spherical Jeans model, three projections (los, sky-radial, sky-tangential) | `scripts/jeans.py` | — |
| Star-by-star likelihood fit: NFW, Zhao (free inner slope), FDM (soliton + NFW) profile likelihood over m22 | `scripts/fit_fdm.py` | `results/fits/*.json` |

Python: numpy, scipy, emcee, astropy (fits); pyarrow for the fetch step.
| Summary tables and robustness checks; figures | `scripts/summarize.py`, `scripts/make_figures.py` | `results/summary.md`, `results/*.png` |

## Result

For one boson mass shared by all four galaxies, the summed profile likelihood excludes m22 ≤ 1 (−2ΔlnL = 12 at
m22 = 1, 26 at 0.7, 70 at 0.3). It also excludes a band m22 ≈ 3–15 at ≥ 3σ. The best fit is the NFW-like limit;
m22 ≈ 1.5–2 with 450–570 pc cores is ~2σ worse, and fully allowed under the strict Schive+2014 core–halo relation.

- **The constraint comes from the DR4 proper motions.** With line-of-sight velocities alone, m22 = 1 gives −2ΔlnL = 0.8.
- **The m22 ≤ 0.7 exclusion is robust** to:
  - anisotropy range;
  - distance prior;
  - optimizer seed;
  - the core–halo prior;
  - dropping any one galaxy.
- **The m22 = 1 exclusion depends on Sculptor.**

![profile likelihood, variants](results/m22_variants.png)
