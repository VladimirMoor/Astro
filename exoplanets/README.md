# ExoPlanets: large transit timing anomalies

Search for transiting planets and candidates whose transit times drift by hours to days
(far beyond typical TTVs). Project plan: [exoplanet-ttv-brief.md](exoplanet-ttv-brief.md).

## Setup

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

`setuptools` is listed because `batman` still imports `distutils`, which is gone from Python 3.12+.

## Usage

Measure every transit of a KOI and build its O-C diagram:

```bash
.venv/bin/python scripts/measure_oc.py K00142.01
```

Outputs go to `results/<KOI>/`: `transit_times.csv`, `summary.json`, `oc.png`.
Downloaded light curves are cached in `data/` (not in git).

Synthetic injection-recovery checks:

```bash
.venv/bin/python tests/test_timing.py
```

## How timing works

- `ttv/lightcurve.py`: Kepler PDCSAP quarters, normalised and stitched; sigma-clipped
  Savitzky-Golay flattening (no transit mask, so no ephemeris needed).
- `ttv/model.py`: batman transit template integrated over the 29.4 min exposure.
- `ttv/timing.py`: per transit, a coarse template search in a window up to +-0.45 P around
  the predicted time (so shifts of many hours or days are found, not lost), then a fine fit of
  template x quadratic baseline on the raw flux. Error from Delta chi^2 = 1, inflated by the
  reduced chi^2.
- `ttv/oc.py`: weighted linear ephemeris and O-C.

Times are BKJD = BJD_TDB - 2454833 throughout.
