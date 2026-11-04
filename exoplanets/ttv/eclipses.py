"""Masking eclipses of an eclipsing binary host (e.g. circumbinary planets)."""

import numpy as np


def eclipse_mask(time, period, t_primary, t_secondary=None, half_width=0.15):
    """True for points inside primary/secondary eclipses (+-half_width days)."""
    mask = np.zeros_like(time, dtype=bool)
    for t_ecl in (t_primary, t_secondary):
        if t_ecl is None:
            continue
        phase = (time - t_ecl + 0.5 * period) % period - 0.5 * period
        mask |= np.abs(phase) <= half_width
    return mask


def villanova_ephemeris(kic, cache_dir=None):
    """Eclipse ephemeris of a Kepler EB from the Villanova catalogue page (rows marked InCat True):
    list of dicts with period, t0 (BKJD), pdepth, sdepth, pwidth, swidth (phase units), sep (phase
    of the secondary). Cached as JSON. Other rows of the page (e.g. a circumbinary planet's
    transits, flagged "Pl") are left out."""
    import json
    import re
    import urllib.request
    from pathlib import Path

    from . import BKJD_OFFSET
    cache_dir = Path(cache_dir or Path(__file__).resolve().parent.parent / "data" / "villanova")
    cache = cache_dir / f"{kic}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    html = urllib.request.urlopen(f"https://keplerebs.villanova.edu/overview/?k={kic}", timeout=90).read().decode()
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]*>", " ", html))
    num = r"(-?\d+(?:\.\d+)?)"
    rows = []
    for m in re.finditer(r"\b(True|False) " + " ".join([num] * 10), text):
        if m.group(1) != "True":
            continue
        p, _, t0, _, pd_, sd, pw, sw, sep, morph = map(float, m.groups()[1:])
        rows.append({"period": p, "t0": t0 + 2400000.0 - BKJD_OFFSET, "pdepth": pd_, "sdepth": sd,
                     "pwidth": pw, "swidth": sw, "sep": sep, "morph": morph})
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(rows))
    return rows


def villanova_mask(time, ephemerides, margin=0.05, scale=0.75, default_width=0.02):
    """True inside every catalogued eclipse: +-(scale x width x P + margin) days around the primary
    and the secondary (width in phase units, default_width where the catalogue has none)."""
    mask = np.zeros_like(time, dtype=bool)
    for e in ephemerides:
        for width, phase, depth in ((e["pwidth"], 0.0, e["pdepth"]), (e["swidth"], e["sep"], e["sdepth"])):
            if depth < 0 and width < 0:
                continue                                     # no such eclipse in the catalogue
            w = width if width > 0 else default_width
            mask |= eclipse_mask(time, e["period"], e["t0"] + phase * e["period"], None,
                                 half_width=scale * w * e["period"] + margin)
    return mask


def eclipse_mask_from_data(time, flux, ephemerides, margin=0.05, scale=0.75, default_width=0.02,
                           search=2.0, deep_frac=0.6, deep_min=0.03):
    """Like villanova_mask, but every eclipse is centred on the data: the deepest point (running
    median of 3 cadences) within +-max(0.3 d, search x eclipse width) of the catalogue time, when
    it is at least half the catalogue depth deep (catalogue periods drift by hours over four
    years, and eclipse timing variations move eclipses further). Then also every point deeper than
    max(deep_min, deep_frac x the shallower catalogued eclipse), padded by the widest eclipse
    half-width: eclipses the catalogue does not predict (apsidal motion, a third star)."""
    from scipy.ndimage import median_filter
    smooth = median_filter(flux, size=3, mode="nearest")
    mask = np.zeros_like(time, dtype=bool)
    half_max, depths = 0.0, []
    for e in ephemerides:
        P = e["period"]
        for width, phase, depth in ((e["pwidth"], 0.0, e["pdepth"]), (e["swidth"], e["sep"], e["sdepth"])):
            if depth < 0 and width < 0:
                continue
            w = width if width > 0 else default_width
            half = scale * w * P + margin
            half_max = max(half_max, half)
            if depth > 0:
                depths.append(depth)
            t_ref = e["t0"] + phase * P
            win = max(0.3, search * w * P)
            for n in range(int(np.floor((time.min() - t_ref) / P)) - 1, int(np.ceil((time.max() - t_ref) / P)) + 2):
                tc = t_ref + n * P
                near = np.abs(time - tc) <= win
                if near.sum() >= 3:
                    i = np.argmin(smooth[near])
                    if depth <= 0 or 1.0 - smooth[near][i] >= 0.5 * depth:
                        tc = time[near][i]
                mask |= np.abs(time - tc) <= half
    if depths:
        deep = smooth < 1.0 - max(deep_min, deep_frac * min(depths))
        for t in time[deep]:
            mask |= np.abs(time - t) <= half_max
    return mask
