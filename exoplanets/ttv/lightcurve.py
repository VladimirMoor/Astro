"""Loading and detrending Kepler light curves."""

from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
KEPLER_LONG_CADENCE = 0.020434  # days (29.4 min)


def _plain(x):
    """lightkurve >= 2.5 returns astropy Masked arrays; masked entries become NaN."""
    if hasattr(x, "unmasked"):
        return np.where(x.mask, np.nan, x.unmasked)
    return np.asarray(x, dtype=float)


def load_kepler(kic, exptime="long"):
    """All Kepler PDCSAP quarters, each normalised to its median and stitched.

    Returns a dict of numpy arrays: time [BKJD], flux, flux_err, quarter.
    The stitched arrays are cached in data/ so that reruns do not touch MAST.
    """
    cache = DATA_DIR / "lc" / f"kic{kic}_{exptime}.npz"
    if cache.exists():
        return dict(np.load(cache))

    import lightkurve as lk

    search = lk.search_lightcurve(f"KIC {kic}", mission="Kepler", author="Kepler", exptime=exptime)
    if len(search) == 0:
        raise ValueError(f"No Kepler {exptime}-cadence data for KIC {kic}")
    collection = search.download_all(flux_column="pdcsap_flux", download_dir=str(DATA_DIR / "mast"))

    parts = {"time": [], "flux": [], "flux_err": [], "quarter": []}
    for lc in collection:
        lc = lc.remove_nans().normalize()
        parts["time"].append(_plain(lc.time.value))
        parts["flux"].append(_plain(lc.flux.value))
        parts["flux_err"].append(_plain(lc.flux_err.value))
        parts["quarter"].append(np.full(len(lc), lc.meta["QUARTER"], dtype=float))
    data = {k: np.concatenate(v) for k, v in parts.items()}
    keep = np.isfinite(data["time"]) & np.isfinite(data["flux"])
    order = np.argsort(data["time"][keep])
    data = {k: v[keep][order] for k, v in data.items()}

    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **data)
    return data


def flatten(time, flux, window_days=1.0, cadence=KEPLER_LONG_CADENCE):
    """Remove slow trends with a sigma-clipped Savitzky-Golay filter.

    Transits are clipped away from the trend fit by the iterative sigma clipping,
    so no transit mask (and no ephemeris) is needed. Used only for the coarse
    transit search and for stacking; precise timing uses the raw flux with a
    local polynomial baseline.
    """
    import lightkurve as lk
    from astropy.time import Time

    window = int(window_days / cadence) | 1
    lc = lk.LightCurve(time=Time(time, format="bkjd", scale="tdb"), flux=flux)
    return _plain(lc.flatten(window_length=window, polyorder=2, break_tolerance=10, sigma=3, niters=5).flux.value)
