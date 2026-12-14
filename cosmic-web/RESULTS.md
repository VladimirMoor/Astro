# Cosmic web: Voronoi cells of SDSS galaxies (2026-10-12)

**Literature.** Voronoi tessellations of galaxies are standard in cosmology:
- density estimates and void finders: ZOBOV, VIDE (review: arXiv:2012.08965);
- the volume distribution of cells and the number of neighbours against random points (Way et al., arXiv:1009.0387, SDSS DR7). Galaxy cells are far more varied in size.

We found no study of the complete combinatorial type of galaxy cells (Weinberg codes, symmetry at a fixed face count).

**Data** (`web.py`).
- SDSS DR17 main galaxy sample: r < 17.77 after extinction, spectroscopic redshift z = 0.02–0.10, sky region RA 130–235°, Dec −2–60°. 167k galaxies downloaded.
- Volume-limited cut M_r < −20.55 (complete to z = 0.1). This leaves 114 643 galaxies at a uniform mean density.
- Comoving coordinates for flat ΛCDM (H₀ = 70, Ω_m = 0.3).
- Exact 3D Voronoi cells (Delaunay), counted only in a core well inside the survey (RA 145–220°, Dec 8–50°, z 0.035–0.088): 38 209 cells.
- Baseline: the same number of uniform random points in the same region.

**Results.**

| | galaxies | random points |
|---|---|---|
| mean faces ± sd | 15.16 ± 5.04 | 15.53 ± 3.32 |
| spread of log cell volume | 1.39 | 0.45 |
| cells with non-trivial symmetry | 15.7% | 8.4% |

| faces F | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|
| symmetric, galaxies | 0.45 | 0.26 | 0.16 | 0.08 | 0.04 |
| symmetric, random | 0.51 | 0.29 | 0.19 | 0.09 | 0.05 |
| distinct types / 100, galaxies | 61 | 83 | 98 | 98 | 100 |
| distinct types / 100, random | 54 | 81 | 91 | 99 | 100 |

**Conclusions.**
1. Galaxy cells differ from random cells strongly in **size**: the volume spread is 3 times larger (filaments and voids). They also differ in the **spread of face counts** (sd 5.0 against 3.3).
2. But **at a fixed number of faces, their shapes are close to those of random points**: nearly the same symmetric share and the same variety of types. The higher overall symmetric share (15.7%) comes only from the many small, few-faced cells in dense regions. *Corrected 2026-12-14:* at fixed F galaxy cells are in fact slightly **less** symmetric than random cells (see the robustness section below); the "distinct types / 100" row above is a single random subsample and scatters by up to ±6.
3. So the "cosmic foam" is a foam in its geometry (sizes, walls, voids) but not in cell topology. A coarsening foam (Potts model, `research/tissue/RESULTS.md`) has 1.5–3 times more symmetric cells at the same F. In this sense galaxies behave like plant tissue: both are close to random.

**Caveats.**
- Redshift-space distortions ("fingers of God") stretch clusters along the line of sight.
- The survey footprint has holes that the random points do not reproduce.
- Both mainly affect cells near clusters and near edges.
- The core region and the volume-limited cut reduce, but do not remove, these effects.

# Robustness checks (2026-12-14)

Code: [robustness.py](robustness.py); numbers: `data/robustness*.json`.
`web.py` was rerun from a fresh SkyServer download (query in its docstring) and gives the same sample (114 643 galaxies) and the same table.

**Metric.** For each face count F the share of symmetric cells (symmetry order > 1) is compared with a random-point
reference at the same F; the differences are averaged with the sample's own weights (number of cells at each F).
This "excess symmetry at fixed F" removes the effect of the different F distributions. Errors are binomial.
"Distinct types / 100" is now the mean over 20 random subsamples.

**1. SDSS itself: a small deficit.** Galaxies (M_r < −20.55) against random points: excess = **−0.015 ± 0.003**.
At F = 10, 12, 13: 0.45 / 0.16 / 0.08 against 0.51 / 0.19 / 0.09. Galaxy cells are slightly *less* symmetric at fixed F.

**2. Fingers of God are not the cause.** The SDSS group catalogue of Tempel et al. 2017 (A&A 602, A100; VizieR
J/A+A/602/A100/table1, IDIA mirror) gives each galaxy's comoving distance as observed (`Dist`) and after suppressing
the fingers of God (`Distcor`). Same region, core and volume limit (M_r < −20.55; 125 574 galaxies):

| | excess symmetry at fixed F |
|---|---|
| redshift space (`Dist`) | −0.013 ± 0.003 |
| fingers of God suppressed (`Distcor`) | −0.020 ± 0.003 |

The deficit is reproduced by an independent reduction of the same survey and survives (slightly grows) when groups are compressed.

**3. What the statistic can see: toy point processes** (60 000 points in a unit cube, cells in the inner 60%):

| process | excess symmetry | distinct types / 100 at F = 12 |
|---|---|---|
| Poisson (reference) | 0.000 ± 0.003 | 94 |
| Thomas clusters, 5 points, tight | −0.021 ± 0.005 | 97 |
| Thomas clusters, 20 points + 30% field | +0.003 ± 0.005 | |
| Voronoi model (points on nodes, filaments, walls of a random tessellation) | −0.008 ± 0.004 | 95 |
| **random sequential packing (repulsion), φ = 0.30** | **+0.042 ± 0.003** | **76** |

Repulsion roughly doubles the symmetric share at every F (F = 10: 0.80 against 0.54; F = 12: 0.33 against 0.18) and
cuts the variety of types: local order is detected at ~15σ. Clustering gives zero or a small deficit, as galaxies do.

**4. Luminosity thresholds (looking for halo exclusion).** Bright central galaxies cannot sit closer than their halo
radii, which is a form of repulsion. Same region and core, matched random points for each threshold:

| M_r < | galaxies | core cells | excess symmetry |
|---|---|---|---|
| −20.55 | 114 121 | 38 040 | −0.012 ± 0.003 |
| −21.0 | 68 397 | 22 900 | −0.018 ± 0.004 |
| −21.5 | 31 768 | 10 664 | −0.016 ± 0.005 |
| −22.0 | 10 938 | 3 723 | −0.007 ± 0.009 |

No excess at any threshold. For M_r < −22 the 2σ upper limit is +0.011, a quarter of the packing signal. Not surprising:
the mean spacing of these galaxies (6–20 Mpc) is far larger than halo radii (~1–2 Mpc), so halo exclusion hardly changes
which galaxies are Voronoi neighbours.

**5. Fibre collisions.** SDSS could not observe both galaxies of a pair closer than 55″ on one plate, an artificial
angular repulsion. Removing one galaxy from every pair closer than 55″ (3 812 pairs) gives −0.011 ± 0.003; closer than 3′
(32 027 pairs, 22 087 galaxies removed) gives −0.016 ± 0.003. The result does not depend on close pairs.

**6. Where the deficit lives (environment).** `robustness.py env`, `data/robustness_env.json`. Galaxy cells (M_r < −20.55)
are split into terciles by volume *among cells with the same F*; the random cells are split the same way.
Even without clustering, symmetry depends on size at fixed F: large-for-their-F random cells are more often symmetric
(+0.85 ± 0.26 pp), small ones less (−0.61 ± 0.26 pp). Comparing like with like:

| tercile (volume at fixed F) | galaxies vs random cells of the same tercile | toy Thomas clusters vs Poisson, same tercile |
|---|---|---|
| small | +0.2 ± 0.5 pp | −1.2 ± 0.8 pp |
| middle | −0.6 ± 0.5 pp | −1.7 ± 0.8 pp |
| large | **−3.2 ± 0.5 pp** | −2.3 ± 0.8 pp |

In SDSS the deficit sits in cells that are large for their face count; small-for-F galaxy cells look like random ones.
In absolute volume (relative to the mean cell): dense regions (V < 0.37 ⟨V⟩, 15 249 cells) −1.5 ± 0.5 pp, intermediate
−1.1 ± 0.3 pp, void-like cells (V > 1.65 ⟨V⟩, 3 458 cells) −0.2 ± 0.3 pp. The toy cluster process has a deficit in every
tercile, so the SDSS pattern is only marginally different (1–2σ per tercile) and is not a clean discriminator.

**7. Lopsided cells do not explain it.** `robustness.py lop`, `data/robustness_lop.json`. The offset of a galaxy from the
centre of mass of its cell (in units of V^(1/3)) measures the local density gradient: median 0.39 for galaxies against
0.20 for random points. Matching in F *and* in this offset (five bins by random-point quintiles) leaves the deficit
unchanged: −1.27 ± 0.37 pp, negative in every bin. Galaxy cells are strongly lopsided, but the topological deficit is
not a by-product of that.

**8. A ΛCDM mock with the right two-point function gives a smaller deficit.** `robustness.py lognormal [fine]`,
`data/robustness_lognormal.json`, `data/robustness_lognormal_fine.json`. Lognormal galaxy fields in a periodic box
(420 Mpc, grid 256³, cell 1.64 Mpc) with the CAMB matter spectrum of the Uchuu (Planck) cosmology, grown to z = 0.066,
linear bias b, Poisson-sampled at the SDSS density (0.00287 Mpc⁻³, mean spacing 7.0 Mpc). Redshift space: shifts along
one axis by f·ψ (linear velocities from the same phases, f = 0.56), plus optionally a Gaussian 300 km/s per galaxy for
fingers of God. The measured mock spectrum matches b²P(k) in real space and the Kaiser boost (monopole 1.3, expected 1.36)
in redshift space. Reference: Poisson points in the same box; 50 000 cells per set, two seeds.

| mock | excess symmetry at fixed F | sd(ln V) |
|---|---|---|
| b = 1.2, real space | −0.45 ± 0.14 pp | 1.32 |
| b = 1.2, linear redshift space | −0.58 ± 0.16 pp | 1.55 |
| b = 1.2, redshift space + 300 km/s | −0.02 ± 0.13 pp | 1.27 |
| b = 1.6, real space | −0.32 ± 0.14 pp | 1.55 |
| b = 1.6, linear redshift space | −0.45 ± 0.16 pp | 1.79 |
| b = 1.6, redshift space + 300 km/s | −0.06 ± 0.14 pp | 1.46 |
| *SDSS (for comparison)* | *−1.2 … −2.0 pp* | *1.39* |

A finer grid (210 Mpc box, cell 0.82 Mpc, six seeds of 27 000 cells) gives the same: −0.31 ± 0.11 / −0.64 ± 0.12 /
+0.14 ± 0.11 pp, so the grid does not wash anything out. The seed-to-seed scatter is ~1.5 times the binomial error,
so all binomial errors here (SDSS included) should be read as ×1.5.

The lognormal mocks reproduce the spread of cell volumes of SDSS (sd ln V 1.3–1.5 against 1.39), yet their topological
deficit is 2–4 times smaller, and velocity dispersion washes it out altogether, as one would expect from the Tempel test,
where compressing the groups made the SDSS deficit deeper. SDSS against the mocks with errors ×1.5: real space
(Tempel `Distcor`, −2.0) vs −0.3 … −0.45: ≈ 3.5σ; redshift space (−1.2 … −1.5) vs −0.6 … 0.0: ≈ 2–3σ. A lognormal field has
the right two-point function and a one-point distribution close to the real one, but not the higher-order structure
(compact groups, filaments). So the deficit is most likely set by that structure, the toy Thomas clusters (−2.1) being
the closest analogue; a proper test needs an N-body mock with halo occupation (Uchuu-SDSS), whose server
(skun.iaa.es) timed out on 2026-12-14.

**DESI DR1** (independent survey, official randoms with the real footprint) was the next step; the DESI public data server
(data.desi.lbl.gov) returned 504 on 2026-12-14, to be retried.

**Updated conclusion.** At a fixed number of faces, galaxy Voronoi cells look like the cells of a clustered but disordered
point process: slightly less symmetric than random cells (−0.012 … −0.020 in the symmetric share), like toy cluster
processes, and with no sign of local order. A lognormal ΛCDM mock with the same two-point function and the same spread of
cell volumes gives only a third of the deficit (≈ 2–3.5σ apart), so the deficit seems to carry information beyond the
power spectrum. This holds in redshift space and with fingers of God suppressed, for all
luminosity thresholds and without close pairs. The statistic itself is sensitive: real repulsion would show up as
+0.04. Literature check (arXiv, web search, Skydex; 2026-12-14): Voronoi volumes and face counts of galaxies are known,
complete combinatorial types (Weinberg codes) of galaxy cells were not found; ADS not checked directly.

**Re-downloading the Tempel extract** (not in git, 26 MB): IDIA VizieR mirror, `asu-tsv`, source
`J/A+A/602/A100/table1`, columns `GalID,GroupID,Ngal,zcmb,Dist,Distcor,RAJ2000,DEJ2000,rMAG,rmag`,
`DEJ2000=-2..60`, `zcmb=0.02..0.10`, in RA chunks of 15° from 130° to 235° (`data/tempel/t_<ra>.tsv`).

