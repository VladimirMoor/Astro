"""Per-target metrics of how anomalous an O-C diagram is, and a coarse category."""

import numpy as np
import pandas as pd


def _level_switches(oc, duration, min_frac=0.2):
    """How often consecutive O-C points jump between two separate levels.

    Two levels further apart than 2 durations, each with >= min_frac of the
    points, are two events in the window (both eclipses of an eccentric
    binary, which need not be P/2 apart) when the points alternate between
    them; a real jump of the transit times keeps each level in one block of
    time and switches once or twice. oc in time order. 0 without two levels.
    """
    s = np.sort(oc)
    if len(s) < 5:
        return 0
    gaps = np.diff(s)
    i = int(np.argmax(gaps))
    if gaps[i] <= 2 * duration or min(i + 1, len(s) - i - 1) < min_frac * len(s):
        return 0
    upper = oc > s[i]
    return int(np.sum(upper[1:] != upper[:-1]))


def oc_metrics(times, period, duration, min_ok=8, min_frac_ok=0.5):
    """times: output of measure_transit_times with an `oc` column. duration in days."""
    # windows whose event belongs to another object or fell in a gap say nothing about this one
    has_data = ~times.flag.isin(["no_data", "shared", "gap_alias", "second_event"])
    ok = times[times.flag == "ok"].sort_values("epoch")
    m = {
        "n_epochs_data": int(has_data.sum()),
        "n_ok": int(len(ok)),
        "n_weak": int((times.flag == "weak").sum()),
        "n_step": int((times.flag == "step").sum()),
        "n_shared": int((times.flag == "shared").sum()),
        "n_gap_alias": int((times.flag == "gap_alias").sum()),
        "n_second_event": int((times.flag == "second_event").sum()),
        "n_displaced": int(times.get("displaced", pd.Series(False, index=times.index)).fillna(False).astype(bool).sum()),
        "frac_ok": float(len(ok) / max(has_data.sum(), 1)),
    }
    if len(ok) < min_ok:
        m["category"] = "insufficient"
        return m
    if m["frac_ok"] < min_frac_ok:
        # a timeable signal shows up in most windows with data; a few "transits" out of
        # hundreds of windows are noise passing the threshold, and their O-C is meaningless
        m["category"] = "sporadic"
        return m

    oc, err = ok.oc.values, ok.tc_err.values
    halfrange = 0.5 * (np.percentile(oc, 95) - np.percentile(oc, 5))
    chi2_dof = np.sum((oc / err) ** 2) / (len(ok) - 2)
    # robust version: a couple of stray points must not turn a flat O-C into a "TTV"
    # (median of a chi^2_1 variable is 0.455)
    chi2_robust = np.median(((oc - np.median(oc)) / err) ** 2) / 0.455
    n_outliers = int(np.sum(np.abs(oc - np.median(oc)) > 2 * duration))
    consecutive = np.diff(ok.epoch.values) == 1
    jumps = np.abs(np.diff(oc))[consecutive]
    odd = ok.epoch.values % 2 == 1
    depth = ok.depth.values
    if odd.sum() >= 3 and (~odd).sum() >= 3:
        d_odd, d_even = depth[odd], depth[~odd]
        se = np.hypot(d_odd.std(ddof=1) / np.sqrt(len(d_odd)), d_even.std(ddof=1) / np.sqrt(len(d_even)))
        odd_even_sigma = abs(d_odd.mean() - d_even.mean()) / se if se > 0 else np.nan
    else:
        odd_even_sigma = np.nan

    m.update({
        "oc_halfrange_h": float(halfrange * 24),
        "oc_halfrange_dur": float(halfrange / duration),
        "oc_halfrange_period": float(halfrange / period),
        "oc_rms_h": float(np.std(oc) * 24),
        "median_err_min": float(np.median(err) * 1440),
        "chi2_dof": float(chi2_dof),
        "chi2_robust": float(chi2_robust),
        "n_outliers": n_outliers,
        "max_jump_h": float(jumps.max() * 24) if jumps.size else np.nan,
        # O-C near +-P/2: primary and secondary eclipses, or two objects, mixed in one ephemeris
        "frac_half_period": float(np.mean(np.abs(oc) > 0.3 * period)),
        "odd_even_depth_sigma": float(odd_even_sigma),
        "depth_median_ppm": float(np.median(depth) * 1e6),
        "depth_scatter": float(np.std(depth) / np.median(depth)) if np.median(depth) > 0 else np.nan,
    })

    m["n_level_switches"] = _level_switches(oc, duration)
    if m["frac_half_period"] > 0.2 or m["n_level_switches"] >= 4:
        cat = "half_period_mix"         # two events mixed in one ephemeris
    elif chi2_robust < 3:
        cat = "linear"
    elif halfrange >= 1.0:
        cat = "extreme"                 # >= 1 day
    elif halfrange >= duration:
        cat = "large"                   # beyond the transit duration: conventional pipelines lose it
    else:
        cat = "ttv"
    m["category"] = cat
    return m
