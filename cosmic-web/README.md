# Cosmic web: combinatorial types of galaxy Voronoi cells

Exact 3D Voronoi cells of 114 643 SDSS DR17 galaxies (volume-limited, z = 0.02-0.10) against uniform
random points: number of faces, cell volumes, Weinberg codes and symmetry of each cell.
Results: [RESULTS.md](RESULTS.md); code: [web.py](web.py); summary numbers: `data/web_summary.json`.
Robustness checks (fingers of God, toy processes, luminosity thresholds, fibre collisions, environment, lopsidedness, lognormal ΛCDM mocks, N-body mock UniverseMachine, groups): [robustness.py](robustness.py), section in RESULTS.md.
Interactive 3D scene on the site: [cells3d_export.py](cells3d_export.py) writes real cells of a 72 × 72 × 12 Mpc slab
(259 galaxies and random points of the same density) to `site/data/cosmic_cells.json`, shown by `site/js/cosmic3d.js` (three.js).

Moved here from the GEOTILES repository (`research/cosmic`, commit b52cb8a).
