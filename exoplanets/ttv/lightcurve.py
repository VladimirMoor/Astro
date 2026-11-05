"""Loading and detrending Kepler light curves."""

import re
import time
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
KEPLER_LONG_CADENCE = 0.020434  # days (29.4 min)


def _plain(x):
    """lightkurve >= 2.5 returns astropy Masked arrays; masked entries become NaN."""
    if hasattr(x, "unmasked"):
        return np.where(x.mask, np.nan, x.unmasked)
    return np.asarray(x, dtype=float)


def load_kepler(kic, exptime="long", keep_fits=True):
    """All Kepler PDCSAP quarters, each normalised to its median and stitched.

    Returns a dict of numpy arrays: time [BKJD], flux, flux_err, quarter.
    The stitched arrays are cached in data/ so that reruns do not touch MAST.
    keep_fits=False deletes the quarter files fetched by _download_direct once the stitched
    arrays are cached (~6 MB per star; large samples need only the cache).
    """
    cache = DATA_DIR / "lc" / f"kic{kic}_{exptime}.npz"
    if cache.exists():
        return dict(np.load(cache))

    import lightkurve as lk

    try:
        collection = _download_direct(kic, exptime)
    except Exception:
        collection = None
    if collection is None:
        for attempt in range(3):                # MAST queries on a slow link sometimes come back empty
            search = lk.search_lightcurve(f"KIC {kic}", mission="Kepler", author="Kepler", exptime=exptime)
            if len(search):
                break
            time.sleep(10)
        if len(search) == 0:
            raise ValueError(f"No Kepler {exptime}-cadence data for KIC {kic}")
        for attempt in range(4):
            try:
                collection = search.download_all(flux_column="pdcsap_flux", download_dir=str(DATA_DIR / "mast"))
                break
            except lk.LightkurveError as exc:
                # a truncated download, or an error page saved as .fits, stays in the cache and is never
                # refetched: delete it and try again
                bad = re.search(r"(/\S+\.fits)", str(exc))
                if attempt == 3 or not bad or not Path(bad.group(1)).exists():
                    raise
                Path(bad.group(1)).unlink()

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
    direct = DATA_DIR / "mast" / "direct" / f"{int(kic):09d}"
    if not keep_fits and direct.exists():
        for f in direct.glob("*.fits"):
            f.unlink()
        direct.rmdir()
    return data


ARCHIVE_URL = "https://archive.stsci.edu/missions/kepler/lightcurves/{d4}/{kic9}/"


def _download_direct(kic, exptime="long", timeout=60, threads=4):
    """All quarters straight from the static archive directory of the star, with a timeout on every
    request: the MAST API (lightkurve search and download) hung on open sockets for hours and lost
    name resolution in bursts. Quarters are fetched `threads` at a time. None when the star has no
    directory there."""
    from concurrent.futures import ThreadPoolExecutor

    import lightkurve as lk
    import requests
    kic9 = f"{int(kic):09d}"
    url = ARCHIVE_URL.format(d4=kic9[:4], kic9=kic9)
    r = requests.get(url, timeout=timeout)
    if r.status_code == 404:
        return None
    r.raise_for_status()
    suffix = "_llc.fits" if exptime == "long" else "_slc.fits"
    names = sorted(set(re.findall(rf'href="(kplr{kic9}-\d+{suffix})"', r.text)))
    if not names:
        return None
    out_dir = DATA_DIR / "mast" / "direct" / kic9
    out_dir.mkdir(parents=True, exist_ok=True)

    def fetch(name):
        path = out_dir / name
        if not path.exists():
            data = requests.get(url + name, timeout=timeout)
            data.raise_for_status()
            tmp = path.with_suffix(".part")
            tmp.write_bytes(data.content)
            tmp.rename(path)
        return path

    with ThreadPoolExecutor(threads) as pool:
        paths = list(pool.map(fetch, names))
    return lk.LightCurveCollection([lk.read(str(path), flux_column="pdcsap_flux") for path in paths])


ROLLING_BAND_BITS = 131072 | 262144   # SAP_QUALITY bits 18-19: rolling band in the optimal aperture / full mask


def load_quality(kic, timeout=60, threads=4):
    """SAP_QUALITY of every long cadence of the star, read straight from the archive (load_kepler keeps
    only PDC time and flux). Returns dict(time [BKJD], quality, sap_flux and sap_bkg [e/s, the background
    summed over the aperture], channel); cached in data/quality/.

    Needed for the rolling-band flags: electronic "rolling bands" crossing some CCD channels make
    transit-like dips of a few hundred ppm. The star sits on a channel one season (quarter) in four,
    so the dips come back once per Kepler year (372.5 d) and line up into chains, e.g. KIC 10275409
    (channel 26 in Q3, Q7, Q11, Q15: 45-60% of cadences flagged against 5% elsewhere)."""
    import io

    import requests
    from astropy.io import fits
    cache = DATA_DIR / "quality" / f"kic{kic}_long.npz"
    if cache.exists():
        return dict(np.load(cache))
    from concurrent.futures import ThreadPoolExecutor
    kic9 = f"{int(kic):09d}"
    url = ARCHIVE_URL.format(d4=kic9[:4], kic9=kic9)

    def get(u):
        for attempt in range(4):
            try:
                r = requests.get(u, timeout=timeout)
                r.raise_for_status()
                return r
            except requests.RequestException:
                if attempt == 3:
                    raise
                time.sleep(10 * (attempt + 1))

    names = sorted(set(re.findall(rf'href="(kplr{kic9}-\d+_llc.fits)"', get(url).text)))

    def read(name):
        with fits.open(io.BytesIO(get(url + name).content)) as h:
            d = h[1].data
            return (np.array(d["TIME"], dtype=float), np.array(d["SAP_QUALITY"], dtype=np.int32),
                    np.array(d["SAP_FLUX"], dtype=np.float32), np.array(d["SAP_BKG"], dtype=np.float32),
                    np.full(len(d), h[0].header["CHANNEL"], dtype=np.int16))

    with ThreadPoolExecutor(threads) as pool:
        parts = list(pool.map(read, names))
    t = np.concatenate([p[0] for p in parts])
    keep = np.isfinite(t)
    order = np.argsort(t[keep])
    data = {k: np.concatenate([p[i] for p in parts])[keep][order]
            for i, k in enumerate(("time", "quality", "sap_flux", "sap_bkg", "channel"))}
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, **data)
    return data


def rolling_band_frac(quality, tc, half_width=1.0):
    """Share of cadences within +-half_width days of each time in tc flagged as rolling band. The flag
    marks only the strongest bands, cadence by cadence, so a window of a day around the event measures
    whether the channel was affected then better than the few in-transit cadences do."""
    t, rb = quality["time"], (quality["quality"] & ROLLING_BAND_BITS) > 0
    lo = np.searchsorted(t, np.asarray(tc) - half_width)
    hi = np.searchsorted(t, np.asarray(tc) + half_width)
    return np.array([rb[a:b].mean() if b > a else np.nan for a, b in zip(lo, hi)])


def spike_mask(flux, depth, n=5, nsigma=5.0):
    """True for isolated outlying points, up or down (junk cadences of TESS FFI light curves:
    single points at -50% passed as deep transits or broke the baseline of a real one).

    A point is cut when it is further than 2 x depth + nsigma x noise from the running
    median of n points: a real transit (or its ingress) never departs from that
    median by more than its depth, so `depth` (fractional) keeps it safe.
    """
    from scipy.ndimage import median_filter
    resid = flux - median_filter(flux, size=n, mode="nearest")
    sigma = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    return np.abs(resid) > 2.0 * depth + nsigma * sigma


def gap_edge_mask(time, min_gap=0.5, before=0.25, after=0.5):
    """True for points close to data gaps longer than min_gap days.

    After safe modes and downlinks Kepler shows thermal ramps that look like
    transit-sized dips, and the flattening filter is least reliable there.
    """
    mask = np.zeros_like(time, dtype=bool)
    gaps = np.where(np.diff(time) > min_gap)[0]
    for t_end, t_start in zip(time[gaps], time[gaps + 1]):
        mask |= ((time > t_end - before) & (time <= t_end)) | ((time >= t_start) & (time < t_start + after))
    return mask


def flatten(time, flux, window_days=1.0, cadence=KEPLER_LONG_CADENCE):
    """Remove slow trends with a sigma-clipped Savitzky-Golay filter.

    Transits are clipped away from the trend fit by the iterative sigma clipping,
    so no transit mask (and no ephemeris) is needed, but a shallow transit is
    still partly removed. Used for the noise level, flares and stacking; timing
    uses the raw flux with a local polynomial baseline. cadence: of the data
    (the window is set in points), e.g. 200 s / 86400 for TESS FFIs.
    """
    import lightkurve as lk
    from astropy.time import Time

    window = int(window_days / cadence) | 1
    lc = lk.LightCurve(time=Time(time, format="bkjd", scale="tdb"), flux=flux)
    return _plain(lc.flatten(window_length=window, polyorder=2, break_tolerance=10, sigma=3, niters=5).flux.value)
