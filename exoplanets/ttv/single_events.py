"""Single transit-like events, found without any period (stage 3 of the brief).

Planets whose transits drift by days are missed by periodic searches (BLS
folds on one period). Here every dip is found on its own:

1. Matched filter over the whole light curve: at every trial mid-time (step
   a sixth of the duration) and for durations of 1.5-24 h in steps of ~sqrt(2),
   a free-depth transit with a local quadratic baseline (over +-(2.5 durations
   + 6 h): a narrower window absorbs part of the transit) is fitted to the raw
   flux (timing.local_terms). z = depth / error.
2. Red noise: z is divided by its own robust scatter, per duration and
   per stretch of `NOISE_BLOCK` days (both signs: the scatter of fitted
   "depths" over a stretch without transits is the real noise of that
   duration). snr = z / scatter.
3. Peaks above `snr_min` that are the best within +-1 duration, merged over
   durations: the strongest wins, and weaker ones within its baseline window
   are dropped (a deep dip distorts the fits of trials around it).
4. Each event is refined on a fine grid (timing._refine) at its duration and
   the neighbouring ones (the best Delta chi^2 sets the duration) and checked:
   - step: a Kepler sensitivity dropout (drop with exponential recovery,
     timing._step_test) fits better than any symmetric trapezoid centred on
     the event, by Delta chi^2 > step_margin (noise from the flattened flux);
   - low_coverage: less than 60% of the expected cadences within +-2
     durations (an edge of a gap or of a masked eclipse);
   - outlier: one in-transit point carries more than half of the fitted
     dip (cosmic rays and junk cadences, which the spike filter keeps when
     they sit next to another low point);
   - ok otherwise.
   The same peaks on the inverted flux (bumps) are counted as the
   empirical false-alarm level of the star.

Times in BKJD. Masked points (eclipses of a binary host, known transits)
are left out of every fit.
"""

import numpy as np
import pandas as pd

from .lightcurve import gap_edge_mask, spike_mask
from .model import TransitTemplate
from .timing import _refine, _robust_std, _step_test, local_terms

DURATIONS_H = (1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0)    # steps of ~sqrt(2): <= 10% S/N loss
NOISE_BLOCK = 30.0          # days: stretch over which the scatter of z sets the noise of a duration
BASE_DURATION_H = 3.0


def base_template(cadence):
    """Generic transit of BASE_DURATION_H (rp 0.05, b 0.3, long period), integrated over the cadence;
    other durations are its stretches."""
    a = 2500.0
    for _ in range(3):                       # duration scales as 1/a
        tm = TransitTemplate(1000.0, 0.05, a, 0.3, exp_time=cadence)
        a *= tm.duration * 24 / BASE_DURATION_H
    return TransitTemplate(1000.0, 0.05, a, 0.3, exp_time=cadence)


def _peaks(snr, grid, width):
    """Indices of trials above zero that are the maximum within +-width (days)."""
    order = np.argsort(snr)[::-1]
    taken = np.zeros(len(snr), dtype=bool)
    out = []
    for i in order:
        if snr[i] <= 0:
            break
        if taken[i]:
            continue
        out.append(i)
        lo, hi = np.searchsorted(grid, [grid[i] - width, grid[i] + width])
        taken[lo:hi] = True
    return np.array(out, dtype=int)


def _filter(time, flux, use, template, cadence, durations_h):
    """snr of a dip (and of a bump) at every trial, per duration: list of (duration, grid, snr_dip, snr_bump)."""
    out = []
    for d_h in durations_h:
        d = d_h / 24
        s = d_h / BASE_DURATION_H
        step = max(cadence / 2, d / 6)
        grid = np.arange(time[0], time[-1], step)
        half_window = 2.5 * d + 0.25
        A, B = local_terms(time, flux, template, grid, s, cadence, half_window, use)
        with np.errstate(invalid="ignore", divide="ignore"):
            z = np.where(B > 0, A / np.sqrt(B), np.nan)
        # noise per block: robust scatter of z (dominated by trials without a transit), both signs
        snr = np.full(len(grid), np.nan)
        blocks = np.floor((grid - grid[0]) / NOISE_BLOCK).astype(int)
        for b in np.unique(blocks):
            m = (blocks == b) & np.isfinite(z)
            if m.sum() < 20:
                continue
            snr[m] = z[m] / _robust_std(z[m])
        good = np.isfinite(snr)
        out.append((d, grid[good], np.where(snr[good] > 0, snr[good], 0.0), np.where(snr[good] < 0, -snr[good], 0.0)))
    return out


def _merge(per_duration, snr_min, which):
    """Peaks over all durations; the strongest of overlapping ones wins. which: 2 dips, 3 bumps."""
    cands = []
    for item in per_duration:
        d, grid, snr = item[0], item[1], item[which]
        for i in _peaks(snr, grid, d):
            if snr[i] >= snr_min:
                cands.append((snr[i], grid[i], d))
    cands.sort(reverse=True)
    kept = []
    for snr, t, d in cands:
        # a deep event also shows up in the baseline window of trials around it: keep clear of it
        if all(abs(t - t2) > 0.5 * d + 2.5 * d2 + 0.25 for _, t2, d2 in kept):
            kept.append((snr, t, d))
    return kept


def _symmetric_vs_step(t, f, tc, duration, sigma, step):
    """chi^2 gain of the best symmetric trapezoid centred on tc (free total duration 0.3-2.5 x
    duration, ingress fraction 0.05-0.5, free depth, quadratic baseline) minus that of the best
    step (timing._step_test). > 0: the symmetric dip fits better. A fixed transit template cannot
    be used here: unusual real shapes (a planet crossing one star of a binary) fit it badly at
    high S/N, and a step then wins."""
    x = t - tc
    basis = np.stack([np.ones_like(x), x, x**2], axis=1)
    chi2_base = np.sum(((f - basis @ np.linalg.lstsq(basis, f, rcond=None)[0]) / sigma) ** 2)
    best_sym = 0.0
    for total in duration * np.geomspace(0.3, 2.5, 16):
        for frac in (0.05, 0.15, 0.3, 0.5):
            dip = np.clip((0.5 * total - np.abs(x)) / (frac * total), 0.0, 1.0)
            if dip.sum() < 1:
                continue
            design = np.column_stack([basis, -dip])
            resid = f - design @ np.linalg.lstsq(design, f, rcond=None)[0]
            best_sym = max(best_sym, chi2_base - np.sum((resid / sigma) ** 2))
    return best_sym - _step_test(t, f, tc, duration, sigma, step)


def find_events(time, flux, flux_flat, mask=None, durations_h=DURATIONS_H, snr_min=7.0, cadence=None,
                min_dchi2=25.0, step_margin=9.0, max_share=0.5, return_series=False, signed=False):
    """Single transit-like events in one light curve.

    time, flux: raw normalised flux (BKJD); flux_flat: flattened flux, used only for the noise
    level, flares and junk cadences; mask: True for points to leave out (eclipses, known transits).
    Returns (events DataFrame, number of bumps above snr_min), and with return_series also
    {duration [h]: (trial times, snr of a dip)} for chain linking (ttv.chains.link_events);
    signed=True: the series is snr of a dip minus snr of a bump (for ttv.qats).
    """
    cadence = cadence or np.median(np.diff(time))
    mask = np.zeros(len(time), dtype=bool) if mask is None else mask
    sigma = _robust_std(flux_flat[~mask])
    keep = ~mask & ~gap_edge_mask(time) & ~spike_mask(flux_flat, 0.05)
    keep &= flux_flat < 1.0 + 4.0 * sigma                       # flares: transits never go up
    t, f = time[keep], flux[keep]
    use = np.ones(len(t), dtype=bool)
    template = base_template(cadence)
    per_duration = _filter(t, f, use, template, cadence, durations_h)
    dips = _merge(per_duration, snr_min, 2)
    n_bumps = len(_merge(per_duration, snr_min, 3))

    rows = []
    for snr, t0, d in dips:
        coverage = np.sum(np.abs(t - t0) <= 2.0 * d) / (4.0 * d / cadence)
        row = {"t0_coarse": t0, "duration_h": d * 24, "snr": snr, "coverage": coverage, "tc": np.nan, "tc_err": np.nan,
               "depth_ppm": np.nan, "dchi2": np.nan, "dchi2_sym_minus_step": np.nan,
               "flag": "low_coverage"}
        if coverage < 0.6 or np.sum(np.abs(t - t0) <= 3.0 * d) < 10:
            rows.append(row)
            continue
        best = None
        for d2 in [x / 24 for x in durations_h if 0.4 < x / 24 / d < 2.5]:
            near = np.abs(t - t0) <= 3.0 * d2 + 0.25
            shape = lambda dt, s=d2 * 24 / BASE_DURATION_H: (1.0 - template(dt, s)) / template.depth
            fit = _refine(t[near], f[near], shape, t0, d2, min(cadence / 4, d2 / 40))
            if np.isfinite(fit[2]) and (best is None or fit[2] > best[0][2]):
                best = (fit, d2, near, shape)
        if best is None:
            row["flag"] = "weak"
            rows.append(row)
            continue
        (tc, err, dchi2, depth, edge, sig), d, near, shape = best
        # one point carrying the dip (a cosmic ray, a junk cadence): its share of the fitted depth
        inside = near & (np.abs(t - tc) <= 0.5 * d)
        if np.isfinite(tc) and inside.sum() >= 1:
            x = t[near] - tc
            base = np.polyval(np.polyfit(x[np.abs(x) > 0.5 * d], f[near][np.abs(x) > 0.5 * d], 2), t[inside] - tc) \
                if np.sum(np.abs(x) > 0.5 * d) > 5 else np.full(inside.sum(), np.median(f[near]))
            contrib = shape(t[inside] - tc) * (base - f[inside])
            share = contrib.max() / contrib.sum() if contrib.sum() > 0 else 1.0
        else:
            share = np.nan
        noise = max(_robust_std(flux_flat[keep][near]), 1e-6)
        sym_minus_step = _symmetric_vs_step(t[near], f[near], tc if np.isfinite(tc) else t0, d, noise, cadence / 2)
        row.update(max_share=share, n_in=int(inside.sum()), duration_h=d * 24, tc=tc, tc_err=err, depth_ppm=depth * 1e6,
                   dchi2=dchi2, dchi2_sym_minus_step=sym_minus_step)
        if not np.isfinite(err) or not dchi2 >= min_dchi2 or depth <= 0:
            row["flag"] = "weak"
        elif share > max_share:
            row["flag"] = "outlier"
        elif sym_minus_step < -step_margin:
            row["flag"] = "step"
        else:
            row["flag"] = "ok"
        rows.append(row)
    events = pd.DataFrame(rows)
    if not events.empty:
        events = events.sort_values("t0_coarse").reset_index(drop=True)
    if return_series:
        return events, n_bumps, {d * 24: (grid, snr - (bump if signed else 0.0))
                                 for d, grid, snr, bump in per_duration}
    return events, n_bumps
