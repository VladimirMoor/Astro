"""Measuring mid-times of individual transits.

Two stages per transit:

1. Coarse search: slide the template over the flattened light curve within
   +-search_halfwidth of the predicted time. The window can be as wide as
   0.45 P, so transits shifted by many hours or days are still found
   (a narrow window around the linear ephemeris would silently miss them).
2. Refinement: fit template x quadratic baseline to the raw (non-flattened)
   flux in a short chunk around the coarse time, on a fine grid of trial
   mid-times. The mid-time and its error come from the chi^2 curve.

Epoch numbers come from the predicted ephemeris, which is unambiguous only
while |O-C| < P/2; that is why search_halfwidth is capped at 0.45 P.
"""

import numpy as np
import pandas as pd


def _robust_std(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def _coarse_search(t, f_flat, template, t_pred, halfwidth, step):
    grid = np.arange(t_pred - halfwidth, t_pred + halfwidth + step, step)
    sigma = _robust_std(f_flat)
    model = template(t[None, :] - grid[:, None])
    chi2 = np.sum(((f_flat[None, :] - model) / sigma) ** 2, axis=1)
    chi2_flat = np.sum(((f_flat - 1.0) / sigma) ** 2)
    i = np.argmin(chi2)
    return grid[i], chi2_flat - chi2[i], (i == 0 or i == len(grid) - 1)


def _refine(t, f, template, tc0, duration, step):
    """Fine grid of mid-times; baseline is a quadratic in (t - tc0), solved linearly per trial."""
    grid = np.arange(tc0 - 0.5 * duration, tc0 + 0.5 * duration + step, step)
    x = t - tc0
    basis = np.stack([np.ones_like(x), x, x**2], axis=1)              # (N, 3)
    model = template(t[None, :] - grid[:, None])                      # (G, N)
    design = model[:, :, None] * basis[None, :, :]                    # (G, N, 3)
    ata = np.einsum("gni,gnj->gij", design, design)
    atf = np.einsum("gni,n->gi", design, f)
    coef = np.linalg.solve(ata, atf[..., None])[..., 0]               # (G, 3)
    fitted = np.einsum("gni,gi->gn", design, coef)
    resid = f[None, :] - fitted

    i = np.argmin(np.sum(resid**2, axis=1))
    sigma = _robust_std(resid[i])
    chi2 = np.sum((resid / sigma) ** 2, axis=1)

    # chi^2 of a baseline-only fit, for the detection significance
    base_coef = np.linalg.lstsq(basis, f, rcond=None)[0]
    chi2_nontransit = np.sum(((f - basis @ base_coef) / sigma) ** 2)

    # parabola through the chi^2 minimum: tc and Delta chi^2 = 1 error
    near = np.abs(np.arange(len(grid)) - i) <= max(3, int(0.05 * duration / step))
    near &= chi2 - chi2[i] < 25
    a2, a1, _ = np.polyfit(grid[near] - grid[i], chi2[near], 2)
    if a2 <= 0:
        return grid[i], np.nan, chi2_nontransit - chi2[i], (i == 0 or i == len(grid) - 1)
    tc = grid[i] - a1 / (2 * a2)
    dof = len(t) - 4
    err = np.sqrt(1.0 / a2) * np.sqrt(max(chi2[i] / dof, 1.0))
    edge = i == 0 or i == len(grid) - 1
    return tc, err, chi2_nontransit - chi2[i], edge


def measure_transit_times(time, flux, flux_flat, template, period, t0, duration,
                          search_halfwidth=None, refine_halfwidth=None,
                          coarse_step=None, fine_step=0.25 / 1440, min_dchi2=25.0,
                          cadence=None):
    """Mid-time of every transit predicted by (t0, period) that has data.

    Returns a DataFrame with one row per epoch and a `flag` column:
    ok / no_data / low_coverage / weak / edge.
    """
    cadence = cadence or np.median(np.diff(time))
    search_halfwidth = min(search_halfwidth or 0.45 * period, 0.45 * period)
    refine_halfwidth = refine_halfwidth or 3.0 * duration
    coarse_step = coarse_step or cadence / 4

    n_first = int(np.ceil((time.min() - t0) / period - 0.5))
    n_last = int(np.floor((time.max() - t0) / period + 0.5))
    rows = []
    for n in range(n_first, n_last + 1):
        t_pred = t0 + n * period
        row = {"epoch": n, "t_pred": t_pred, "tc": np.nan, "tc_err": np.nan,
               "dchi2": np.nan, "n_in": 0, "flag": "no_data"}
        sel = np.abs(time - t_pred) <= search_halfwidth + duration
        if sel.sum() < duration / cadence:
            rows.append(row)
            continue

        tc0, dchi2_coarse, edge = _coarse_search(time[sel], flux_flat[sel], template,
                                                 t_pred, search_halfwidth, coarse_step)
        n_in = int(np.sum(np.abs(time - tc0) <= 0.5 * duration))
        row["n_in"] = n_in
        if n_in < 0.5 * duration / cadence:
            row["flag"] = "low_coverage"
            rows.append(row)
            continue

        near = np.abs(time - tc0) <= refine_halfwidth
        tc, err, dchi2, edge_fine = _refine(time[near], flux[near], template, tc0, duration, fine_step)
        row.update(tc=tc, tc_err=err, dchi2=dchi2)
        if edge or edge_fine:
            row["flag"] = "edge"
        elif not np.isfinite(err) or dchi2 < min_dchi2:
            row["flag"] = "weak"
        else:
            row["flag"] = "ok"
        rows.append(row)
    return pd.DataFrame(rows)


def stack_transits(time, flux_flat, tc, window):
    """Times relative to the measured mid-times and the flattened flux, for all transits."""
    dt, f = [], []
    for t_mid in tc:
        sel = np.abs(time - t_mid) <= window
        dt.append(time[sel] - t_mid)
        f.append(flux_flat[sel])
    return np.concatenate(dt), np.concatenate(f)
