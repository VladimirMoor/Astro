"""Measuring mid-times of individual transits.

Two stages per transit:

1. Coarse search: a free-depth transit with a local quadratic baseline is
   fitted to the raw flux at every trial mid-time within +-search_halfwidth
   of the predicted time (local_terms). By default the windows are +-P/2,
   so they tile the whole light curve and transits shifted by many hours or
   days are still found (a narrow window around the linear ephemeris would
   silently miss them). Fitting the raw flux keeps the full depth of shallow
   transits; a running-filter flattening without a transit mask (which needs
   the transit times we are looking for) removes up to half of it.
2. Refinement: the same model in a short chunk around the coarse time, on a
   fine grid of trial mid-times. The mid-time and its error come from the
   chi^2 curve.

Look-elsewhere: the wider the window, the deeper the best pure-noise dip.
The best fit of a bump instead of a dip over the same window gives an
empirical noise level for that window, `dchi2_null`. A transit must beat it
by `null_ratio`.

Epoch numbers come from the predicted ephemeris, so they are unambiguous
only while |O-C| < P/2.
"""

import numpy as np
import pandas as pd


def _robust_std(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


MAX_CELLS = 2_000_000          # trials x window points per chunk in local_terms (~16 MB per work array)


def local_terms(t, f, template, grid, stretch, cadence, half_window, use):
    """Free-depth transit fit with a local quadratic baseline, for every trial mid-time in `grid`.

    Model within +-half_window of the trial: quadratic baseline minus
    depth x shape (shape peaks at 1). Returns A = -<P s, P f>, B = <P s, P s>
    with the baseline projected out (not yet divided by the noise variance):
    Delta chi^2 = A^2 / B for A > 0, and A < 0 is the same fit to a bump, the
    look-elsewhere null. Fitting the baseline on the raw flux keeps the full
    depth of shallow transits, which a running-filter flattening partly
    removes (by ~2x in depth for a 7 h transit and a 1.2 d filter).
    Trials whose in-transit part, or either side of the baseline, has too few
    points get A = B = 0. use: points that may enter (flares excluded).
    """
    width = int(2 * half_window / cadence) + 3
    # the work arrays are (trials x window points); in chunks so that memory stays bounded
    # (2-min TESS data over +-P/2 of a long-period planet would otherwise need ~10 GB per call)
    chunk = max(1, int(MAX_CELLS // width))
    if len(grid) > chunk:
        parts = [local_terms(t, f, template, grid[i:i + chunk], stretch, cadence, half_window, use)
                 for i in range(0, len(grid), chunk)]
        return np.concatenate([a for a, _ in parts]), np.concatenate([b for _, b in parts])
    dur = stretch * template.duration
    idx = np.searchsorted(t, grid - half_window)[:, None] + np.arange(width)[None, :]
    valid = idx < len(t)
    idx = np.minimum(idx, len(t) - 1)
    dt = t[idx] - grid[:, None]
    valid &= (np.abs(dt) <= half_window) & use[idx]
    w = valid.astype(float)
    s = np.where(valid, (1.0 - template(dt, stretch)) / template.depth, 0.0)
    y = np.where(valid, f[idx], 0.0)
    u = dt / half_window
    X = np.stack([w, w * u, w * u**2], axis=2)                          # (G, W, 3)
    xtx = np.einsum("gwi,gwj->gij", X, X) + 1e-9 * np.eye(3)
    xts = np.einsum("gwi,gw->gi", X, s)
    xty = np.einsum("gwi,gw->gi", X, y)
    sol_s = np.linalg.solve(xtx, xts[..., None])[..., 0]
    A = -(np.sum(s * y, axis=1) - np.sum(sol_s * xty, axis=1))
    B = np.sum(s * s, axis=1) - np.sum(sol_s * xts, axis=1)
    quarter = 0.25 * dur / cadence
    n_in = np.sum(valid & (np.abs(dt) <= 0.25 * dur), axis=1)
    n_left = np.sum(valid & (dt < -0.5 * dur), axis=1)
    n_right = np.sum(valid & (dt > 0.5 * dur), axis=1)
    bad = (n_in < quarter) | (n_left < quarter) | (n_right < quarter) | (B <= 0)
    A[bad] = 0.0
    B[bad] = 0.0
    return A, B


def _coarse_search(t, f, f_flat, template, t_pred, halfwidth, step, stretches, cadence, half_window):
    """Best (mid-time, stretch) in the window by Delta chi^2 against the baseline alone.

    Free-depth transit with a local quadratic baseline on the raw flux at
    every trial (local_terms). The best fit of a bump instead of a dip over
    the same window is the look-elsewhere null.
    Returns (tc, dchi2, at_window_edge, stretch, depth, dchi2_null).
    """
    grid = np.arange(t_pred - halfwidth, t_pred + halfwidth + step, step)
    sigma = _robust_std(f_flat)
    use = f_flat < 1.0 + 4.0 * sigma                     # flares: transits never go up
    best = (grid[len(grid) // 2], 0.0, False, 1.0, 0.0)
    null = 0.0
    for s in stretches:
        A, B = local_terms(t, f, template, grid, s, cadence, half_window, use)
        with np.errstate(invalid="ignore", divide="ignore"):
            dchi2 = np.where((A > 0) & (B > 0), A**2 / B, 0.0) / sigma**2
            null = max(null, float(np.max(np.where((A < 0) & (B > 0), A**2 / B, 0.0))) / sigma**2)
        i = np.argmax(dchi2)
        if dchi2[i] > best[1]:
            best = (grid[i], dchi2[i], i == 0 or i == len(grid) - 1, s, A[i] / B[i])
    return (*best, null)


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
                          null_ratio=1.5, step_ratio=0.8, step_excess=3.0, stretches=(0.5, 0.7, 1.0, 1.4, 2.0), cadence=None):
    """Mid-time of every transit predicted by (t0, period) that has data.

    `stretches` are trial durations relative to the template; the best one is
    reported per transit (a rough transit duration variation channel).

    Returns a DataFrame with one row per epoch and a `flag` column:
    ok / no_data / low_coverage / weak / edge / step (a sensitivity drop, not a transit).
    """
    cadence = cadence or np.median(np.diff(time))
    search_halfwidth = min(search_halfwidth or 0.5 * period, 0.5 * period)
    coarse_step = coarse_step or cadence / 2
    half_window = 2.0 * max(stretches) * duration

    n_first = int(np.ceil((time.min() - t0) / period - 0.5))
    n_last = int(np.floor((time.max() - t0) / period + 0.5))
    rows = []
    for n in range(n_first, n_last + 1):
        t_pred = t0 + n * period
        row = {"epoch": n, "t_pred": t_pred, "tc": np.nan, "tc_err": np.nan, "depth": np.nan,
               "stretch": np.nan, "dchi2": np.nan, "dchi2_step": np.nan, "dchi2_step_expected": np.nan, "dchi2_coarse": np.nan, "dchi2_null": np.nan,
               "n_in": 0, "flag": "no_data"}
        sel = np.abs(time - t_pred) <= search_halfwidth + half_window
        if sel.sum() < duration / cadence:
            rows.append(row)
            continue

        tc0, dchi2_coarse, edge, s, _, dchi2_null = _coarse_search(
            time[sel], flux[sel], flux_flat[sel], template, t_pred, search_halfwidth,
            coarse_step, stretches, cadence, half_window)
        dur = s * duration
        n_in = int(np.sum(np.abs(time - tc0) <= 0.5 * dur))
        row.update(stretch=s, dchi2_coarse=dchi2_coarse, dchi2_null=dchi2_null, n_in=n_in)
        if dchi2_coarse <= 0:
            row["flag"] = "low_coverage"
            rows.append(row)
            continue

        near = np.abs(time - tc0) <= (refine_halfwidth or 3.0 * dur)
        if near.sum() < max(2 * dur / cadence, 10):
            row["flag"] = "low_coverage"
            rows.append(row)
            continue
        shape = lambda dt: (1.0 - template(dt, s)) / template.depth
        tc, err, dchi2, depth, edge_fine, sigma = _refine(time[near], flux[near], shape, tc0, dur, fine_step)
        dchi2_step = _step_test(time[near], flux[near], tc0, dur, sigma, cadence / 2)
        # a step with fast recovery fits a real transit too (70-90% of its Delta chi^2 at long
        # cadence), so compare with what the step model gets on the noiseless fitted transit
        model = 1.0 - depth * shape(time[near] - tc) if np.isfinite(tc) and depth > 0 else flux[near] * 0 + 1
        step_expected = _step_test(time[near], model, tc0, dur, sigma, cadence / 2)
        row.update(tc=tc, tc_err=err, dchi2=dchi2, dchi2_step=dchi2_step, dchi2_step_expected=step_expected,
                   depth=depth)
        if edge or edge_fine:
            row["flag"] = "edge"
        elif not np.isfinite(err) or dchi2 < min_dchi2 or dchi2_coarse < null_ratio * dchi2_null:
            row["flag"] = "weak"
        elif (dchi2_step >= step_ratio * dchi2 and dchi2 - dchi2_step < min_dchi2
              and dchi2_step - step_expected > step_excess * np.sqrt(4 * step_expected + 8)):
            # a step: nearly as good as the transit, which does not win by an absolute margin
            # (at high S/N a fast-recovering step also mimics a transit), and better than the
            # step gets on a transit by far more than noise (non-central chi^2 with
            # non-centrality step_expected and a few extra parameters); without the last
            # condition most transits at S/N ~ 8 are rejected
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
