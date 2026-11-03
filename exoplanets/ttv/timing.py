"""Measuring mid-times of individual transits.

Two stages per transit:

1. Coarse search: slide the template over the flattened light curve within
   +-search_halfwidth of the predicted time. By default the windows are
   +-P/2, so they tile the whole light curve and transits shifted by many
   hours or days are still found (a narrow window around the linear
   ephemeris would silently miss them).
2. Refinement: fit template x quadratic baseline to the raw (non-flattened)
   flux in a short chunk around the coarse time, on a fine grid of trial
   mid-times. The mid-time and its error come from the chi^2 curve.

Look-elsewhere: the wider the window, the deeper the best pure-noise dip.
The same coarse search on the flux mirrored around 1 (dips become bumps and
vice versa) gives an empirical noise level for that window, `dchi2_null`.
A transit must beat it by `null_ratio`.

Epoch numbers come from the predicted ephemeris, so they are unambiguous
only while |O-C| < P/2.
"""

import numpy as np
import pandas as pd


def _robust_std(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def filter_terms(t, f_flat, template, grid, stretch, cadence):
    """Matched-filter sums for trial mid-times `grid`: sum(shape x dip), sum(shape^2).

    Only points under the (stretched) template contribute. Trials whose
    in-transit part is less than half covered by data get zero for both:
    next to gaps a few noisy points mimic a dip too easily. The free-depth
    Delta chi^2 of a trial is sdd^2 / sss / sigma^2 (for sdd > 0), and sums of
    sdd and sss over several transits give the Delta chi^2 of a common depth.
    """
    half = 0.5 * stretch * template.duration
    width = int(2 * half / cadence) + 3
    idx = np.searchsorted(t, grid - half)[:, None] + np.arange(width)[None, :]
    valid = idx < len(t)
    idx = np.minimum(idx, len(t) - 1)
    dt = t[idx] - grid[:, None]
    valid &= np.abs(dt) <= half
    shape = np.where(valid, 1.0 - template(dt, stretch), 0.0)          # template dip, >= 0
    dip = np.where(valid, 1.0 - f_flat[idx], 0.0)
    sdd = np.sum(shape * dip, axis=1)
    sss = np.sum(shape**2, axis=1)
    n_in = np.sum(valid & (np.abs(dt) <= 0.5 * half), axis=1)
    low = n_in < 0.25 * stretch * template.duration / cadence
    sdd[low] = 0.0
    sss[low] = 0.0
    return sdd, sss


def _coarse_search(t, f_flat, template, t_pred, halfwidth, step, stretches, cadence):
    """Best (mid-time, stretch) in the window by Delta chi^2 against a flat line.

    Matched filter with free depth (see filter_terms): for every trial the
    transit depth is solved analytically, so shallower or deeper transits than
    the template are still found.
    Returns (tc, dchi2, at_window_edge, stretch, depth_scale).
    """
    grid = np.arange(t_pred - halfwidth, t_pred + halfwidth + step, step)
    sigma = _robust_std(f_flat)
    best = (grid[len(grid) // 2], 0.0, False, 1.0, 0.0)
    for s in stretches:
        sdd, sss = filter_terms(t, f_flat, template, grid, s, cadence)
        with np.errstate(invalid="ignore", divide="ignore"):
            dchi2 = np.where((sdd > 0) & (sss > 0), sdd**2 / sss, 0.0) / sigma**2
        i = np.argmax(dchi2)
        if dchi2[i] > best[1]:
            best = (grid[i], dchi2[i], i == 0 or i == len(grid) - 1, s, sdd[i] / sss[i])
    return best


def _refine(t, f, shape, tc0, duration, step):
    """Fine grid of mid-times. Model: quadratic baseline minus depth x shape(t - tc),
    linear in (c0, c1, c2, depth) and solved exactly for every trial mid-time.
    shape(dt) is the template dip normalised to 1 at its deepest point."""
    grid = np.arange(tc0 - 0.5 * duration, tc0 + 0.5 * duration + step, step)
    x = t - tc0
    basis = np.stack([np.ones_like(x), x, x**2], axis=1)              # (N, 3)
    dip = shape(t[None, :] - grid[:, None])                           # (G, N)
    design = np.concatenate([np.broadcast_to(basis, dip.shape + (3,)), -dip[:, :, None]], axis=2)
    ata = np.einsum("gni,gnj->gij", design, design)
    ata[:, 3, 3] += 1e-9                       # trial transit fully inside a gap: depth -> 0, not singular
    atf = np.einsum("gni,n->gi", design, f)
    coef = np.linalg.solve(ata, atf[..., None])[..., 0]               # (G, 4)
    fitted = np.einsum("gni,gi->gn", design, coef)
    resid = f[None, :] - fitted

    i = np.argmin(np.sum(resid**2, axis=1))
    sigma = _robust_std(resid[i])
    chi2 = np.sum((resid / sigma) ** 2, axis=1)
    depth = coef[i, 3]

    # chi^2 of a baseline-only fit, for the detection significance
    base_coef = np.linalg.lstsq(basis, f, rcond=None)[0]
    chi2_nontransit = np.sum(((f - basis @ base_coef) / sigma) ** 2)
    edge = i == 0 or i == len(grid) - 1

    # parabola through the chi^2 minimum: tc and Delta chi^2 = 1 error
    near = np.abs(np.arange(len(grid)) - i) <= max(3, int(0.05 * duration / step))
    near &= chi2 - chi2[i] < 25
    if near.sum() < 3 or not np.isfinite(sigma) or sigma <= 0:
        return grid[i], np.nan, np.nan, depth, edge, sigma
    a2, a1, _ = np.polyfit(grid[near] - grid[i], chi2[near], 2)
    if a2 <= 0 or depth <= 0:
        return grid[i], np.nan, chi2_nontransit - chi2[i], depth, edge, sigma
    tc = grid[i] - a1 / (2 * a2)
    dof = len(t) - 5
    err = np.sqrt(1.0 / a2) * np.sqrt(max(chi2[i] / dof, 1.0))
    return tc, err, chi2_nontransit - chi2[i], depth, edge, sigma


def _step_test(t, f, tc0, duration, sigma, step, taus=(0.05, 0.2, 1.0)):
    """Delta chi^2 of the best "step" model against the baseline-only fit.

    Step: quadratic baseline plus a drop at t_s that either stays or recovers
    exponentially with time scale tau, as in Kepler sudden pixel sensitivity
    dropouts. A real transit is symmetric and is fitted far worse by this.
    """
    x = t - tc0
    basis = np.stack([np.ones_like(x), x, x**2], axis=1)
    chi2_base = np.sum(((f - basis @ np.linalg.lstsq(basis, f, rcond=None)[0]) / sigma) ** 2)
    best = 0.0
    for t_s in np.arange(tc0 - duration, tc0 + duration + step, step):
        after = t >= t_s
        if after.sum() < 3 or (~after).sum() < 3:
            continue
        for tau in (*taus, np.inf):
            jump = np.where(after, np.exp(-(t - t_s) / tau), 0.0)
            design = np.column_stack([basis, jump])
            resid = f - design @ np.linalg.lstsq(design, f, rcond=None)[0]
            best = max(best, chi2_base - np.sum((resid / sigma) ** 2))
    return best


def measure_transit_times(time, flux, flux_flat, template, period, t0, duration,
                          search_halfwidth=None, refine_halfwidth=None,
                          coarse_step=None, fine_step=0.25 / 1440, min_dchi2=25.0,
                          null_ratio=1.5, step_ratio=0.8, stretches=(0.5, 0.7, 1.0, 1.4, 2.0), cadence=None):
    """Mid-time of every transit predicted by (t0, period) that has data.

    `stretches` are trial durations relative to the template; the best one is
    reported per transit (a rough transit duration variation channel).

    Returns a DataFrame with one row per epoch and a `flag` column:
    ok / no_data / low_coverage / weak / edge / step (a sensitivity drop, not a transit).
    """
    cadence = cadence or np.median(np.diff(time))
    search_halfwidth = min(search_halfwidth or 0.5 * period, 0.5 * period)
    coarse_step = coarse_step or cadence / 4

    n_first = int(np.ceil((time.min() - t0) / period - 0.5))
    n_last = int(np.floor((time.max() - t0) / period + 0.5))
    rows = []
    for n in range(n_first, n_last + 1):
        t_pred = t0 + n * period
        row = {"epoch": n, "t_pred": t_pred, "tc": np.nan, "tc_err": np.nan, "depth": np.nan,
               "stretch": np.nan, "dchi2": np.nan, "dchi2_step": np.nan, "dchi2_coarse": np.nan, "dchi2_null": np.nan,
               "n_in": 0, "flag": "no_data"}
        sel = np.abs(time - t_pred) <= search_halfwidth + 2 * duration
        if sel.sum() < duration / cadence:
            rows.append(row)
            continue

        t_sel, f_sel = time[sel], flux_flat[sel]
        tc0, dchi2_coarse, edge, s, _ = _coarse_search(t_sel, f_sel, template, t_pred, search_halfwidth,
                                                       coarse_step, stretches, cadence)
        # flares and other upward outliers would inflate the null; transits never go up, so clip them
        f_null = 2.0 - np.minimum(f_sel, 1.0 + 4.0 * _robust_std(f_sel))
        dchi2_null = _coarse_search(t_sel, f_null, template, t_pred, search_halfwidth,
                                    coarse_step, stretches, cadence)[1]
        dur = s * duration
        n_in = int(np.sum(np.abs(time - tc0) <= 0.5 * dur))
        row.update(stretch=s, dchi2_coarse=dchi2_coarse, dchi2_null=dchi2_null, n_in=n_in)
        if dchi2_coarse <= 0:
            row["flag"] = "low_coverage"
            rows.append(row)
            continue

        near = np.abs(time - tc0) <= (refine_halfwidth or 3.0 * dur)
        if near.sum() < 2 * dur / cadence:
            row["flag"] = "low_coverage"
            rows.append(row)
            continue
        shape = lambda dt: (1.0 - template(dt, s)) / template.depth
        tc, err, dchi2, depth, edge_fine, sigma = _refine(time[near], flux[near], shape, tc0, dur, fine_step)
        dchi2_step = _step_test(time[near], flux[near], tc0, dur, sigma, cadence / 2)
        row.update(tc=tc, tc_err=err, dchi2=dchi2, dchi2_step=dchi2_step, depth=depth)
        if edge or edge_fine:
            row["flag"] = "edge"
        elif not np.isfinite(err) or dchi2 < min_dchi2 or dchi2_coarse < null_ratio * dchi2_null:
            row["flag"] = "weak"
        elif dchi2_step >= step_ratio * dchi2 and dchi2 - dchi2_step < min_dchi2:
            # the step model is nearly as good: at high S/N a step with fast recovery also
            # mimics a transit, so a transit must also win by an absolute margin
            row["flag"] = "step"
        else:
            row["flag"] = "ok"
        rows.append(row)
    return pd.DataFrame(rows)


def dip_significance(time, flux, shape, tc, duration):
    """Delta chi^2 and depth of a transit fixed at tc (free depth, quadratic baseline)."""
    near = np.abs(time - tc) <= 3 * duration
    t, f = time[near], flux[near]
    if len(t) < 6:
        return 0.0, 0.0
    x = t - tc
    basis = np.stack([np.ones_like(x), x, x**2], axis=1)
    design = np.column_stack([basis, -shape(x)])
    resid = f - design @ np.linalg.lstsq(design, f, rcond=None)[0]
    resid0 = f - basis @ np.linalg.lstsq(basis, f, rcond=None)[0]
    sigma = _robust_std(resid)
    depth = np.linalg.lstsq(design, f, rcond=None)[0][3]
    return float((np.sum(resid0**2) - np.sum(resid**2)) / sigma**2), float(depth)


def stack_transits(time, flux_flat, tc, window):
    """Times relative to the measured mid-times and the flattened flux, for all transits."""
    dt, f = [np.empty(0)], [np.empty(0)]
    for t_mid in tc:
        sel = np.abs(time - t_mid) <= window
        dt.append(time[sel] - t_mid)
        f.append(flux_flat[sel])
    return np.concatenate(dt), np.concatenate(f)
