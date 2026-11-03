"""Timing of transits too shallow to be seen one by one: groups of consecutive transits.

A group of k consecutive transits (counting only epochs with data) is assumed
to share one offset from the ephemeris. For every trial offset within +-P/2
the matched-filter terms of the member transits are summed with one common
free depth, so the group is detected with ~sqrt(k) times the S/N of a single
transit. Offsets of hours to days that change slowly compared with k periods
are kept; faster variations are averaged out within a group.

The steps follow ttv/timing.py, but every fit is made on the raw flux with a
local quadratic baseline per transit (see local_terms: flattening first would
take away a good part of a shallow transit):
1. coarse search of the offset over +-P/2; the best fit of a bump instead of
   a dip is the look-elsewhere null;
2. fine fit of the common depth and offset; error from Delta chi^2 = 1,
   inflated by the reduced chi^2 and profiled over the transit duration;
3. checks: at least half of the members must have data at the offset, and no
   single transit may carry the detection (a lone outlier or sensitivity
   dropout would otherwise pass as a group).

`measure_grouped` tries several group sizes and keeps the smallest one for
which most groups are detected: the best time resolution the data allow.
"""

import numpy as np
import pandas as pd

from .timing import _robust_std

GROUP_SIZES = (2, 3, 4, 6, 8, 12, 16, 24, 32)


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
    dur = stretch * template.duration
    width = int(2 * half_window / cadence) + 3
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


def epoch_terms(time, flux, flux_flat, template, period, t0, duration, stretches, step, cadence):
    """Local-baseline fit terms of every epoch on one grid of offsets from the ephemeris.

    Returns epochs (E,), offsets (G,), has_data (E,), and arrays A, B of shape
    (E, S, G) divided by each epoch's noise variance (white noise scaled by
    the red-noise factor beta, also returned, shape (E, S)), so that they can
    be summed over the transits of a group. The flattened flux is used only for
    the noise level and to drop flares.
    """
    halfwidth = 0.5 * period
    step = min(step, 0.01 * period)
    half_window = 2.0 * max(stretches) * duration
    offsets = np.arange(-halfwidth, halfwidth + step, step)
    n_first = int(np.ceil((time.min() - t0) / period - 0.5))
    n_last = int(np.floor((time.max() - t0) / period + 0.5))
    epochs = np.arange(n_first, n_last + 1)
    shape = (len(epochs), len(stretches), len(offsets))
    terms = {"A": np.zeros(shape), "B": np.zeros(shape), "beta": np.ones(shape[:2]), "sigma": np.full(len(epochs), np.nan)}
    has_data = np.zeros(len(epochs), dtype=bool)
    for e, n in enumerate(epochs):
        t_pred = t0 + n * period
        sel = np.abs(time - t_pred) <= halfwidth + half_window
        if sel.sum() < duration / cadence:
            continue
        has_data[e] = True
        t, f, ff = time[sel], flux[sel], flux_flat[sel]
        sigma = _robust_std(ff)
        terms["sigma"][e] = sigma
        use = ff < 1.0 + 4.0 * sigma
        for j, s in enumerate(stretches):
            A, B = local_terms(t, f, template, t_pred + offsets, s, cadence, half_window, use)
            A, B = A / sigma**2, B / sigma**2
            # red noise: over the whole window (almost all of it without a transit) the fitted
            # depth over its error, A / sqrt(B), should scatter with unit width; beta is the
            # actual width, and the noise variance is scaled by beta^2
            z = A[B > 0] / np.sqrt(B[B > 0])
            beta = max(_robust_std(z), 1.0) if z.size > 20 else 1.0
            terms["beta"][e, j] = beta
            terms["A"][e, j] = A / beta**2
            terms["B"][e, j] = B / beta**2
    return epochs, offsets, has_data, terms


def make_groups(epochs, has_data, k):
    """Consecutive runs of k epochs with data; a short remainder joins the last group."""
    idx = np.flatnonzero(has_data)
    groups = [idx[i:i + k] for i in range(0, len(idx), k)]
    if len(groups) > 1 and len(groups[-1]) < max(1, k // 2):
        groups[-2] = np.r_[groups[-2], groups[-1]]
        groups.pop()
    return groups


def _curve(A, B, members, min_members, sign=1.0):
    """Group Delta chi^2 against offset for every stretch, zero where too few members have data.
    sign -1: the same for bumps (the look-elsewhere null)."""
    a, b = sign * A[members].sum(0), B[members].sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        dchi2 = np.where((a > 0) & (b > 0), a**2 / b, 0.0)
    n_cov = (B[members] > 0).sum(0)
    dchi2[n_cov < min_members] = 0.0
    return dchi2


def _refine(time, flux, shapes, sigmas, betas, t_preds, offset0, duration, step, cadence):
    """Fine offset of a group on the raw flux: quadratic baseline per transit, common depth.

    The baselines are projected out per transit, so for every trial offset the
    common depth is solved in closed form: Delta chi^2 = A^2 / B with
    A = -sum_n <P s_n, P f_n> / sigma_n^2, B = sum_n <P s_n, P s_n> / sigma_n^2.
    `shapes` are the template at several durations: chi^2 is profiled over them
    (best duration at every offset), otherwise a too short template gives a
    sharp chi^2 minimum and an error bar that is too small at low S/N.
    sigmas, betas: white noise and red-noise factor per transit (and shape),
    from epoch_terms; the noise is not estimated on the short chunk around
    the transit, where a deep transit would inflate it.
    duration: the longest of them. Returns offset, error, Delta chi^2, depth,
    at_edge, index of the best shape, largest share of the detection carried
    by one transit, number of transits used.
    """
    grid = np.arange(offset0 - 0.5 * duration, offset0 + 0.5 * duration + step, step)
    A = np.zeros((len(shapes), len(grid)))
    B = np.zeros_like(A)
    C = 0.0
    parts, n_points = [], 0
    for t_pred, sigma, beta in zip(t_preds, sigmas, betas):
        near = np.abs(time - (t_pred + offset0)) <= 2.0 * duration
        if near.sum() < 1.5 * duration / cadence:
            continue
        t, f = time[near], flux[near]
        x = t - t_pred - offset0
        q, _ = np.linalg.qr(np.stack([np.ones_like(x), x, x**2], axis=1))
        pf = f - q @ (q.T @ f)
        var = sigma**2
        a_n, b_n = np.zeros_like(A), np.zeros_like(B)
        for j, shape in enumerate(shapes):
            s = shape(t[None, :] - t_pred - grid[:, None])              # (G, N)
            ps = s - (s @ q) @ q.T
            v = var * beta[j] ** 2
            a_n[j], b_n[j] = -(ps @ pf) / v, np.sum(ps**2, axis=1) / v      # flux = baseline - depth x shape
        A += a_n
        B += b_n
        C += np.sum(pf**2) / (var * np.mean(beta) ** 2)
        parts.append((a_n, b_n))
        n_points += len(t)
    if len(parts) < 1 or not np.all(B > 0):
        return offset0, np.nan, np.nan, np.nan, False, 0, np.nan, len(parts)
    dchi2_all = np.where(A > 0, A**2 / B, 0.0)
    best_shape = np.argmax(dchi2_all, axis=0)
    dchi2 = dchi2_all.max(axis=0)                                         # profiled over duration
    i = int(np.argmax(dchi2))
    j = int(best_shape[i])
    edge = i == 0 or i == len(grid) - 1
    depth = A[j, i] / B[j, i]
    # leave one transit out: a real group signal loses about 1/k of its Delta chi^2
    loo = [max(A[j, i] - a[j, i], 0.0) ** 2 / max(B[j, i] - b[j, i], 1e-30) for a, b in parts]
    share = 1.0 - min(loo) / dchi2[i] if dchi2[i] > 0 else np.nan
    chi2 = C - dchi2
    result = (grid[i], np.nan, dchi2[i], depth, edge, j, share, len(parts))
    near = np.abs(np.arange(len(grid)) - i) <= max(3, int(0.05 * duration / step))
    near &= chi2 - chi2[i] < 25
    if near.sum() < 3 or depth <= 0:
        return result
    a2, a1, _ = np.polyfit(grid[near] - grid[i], chi2[near], 2)
    if a2 <= 0:
        return result
    dof = max(n_points - 3 * len(parts) - 2, 1)
    inflate = max(chi2[i] / dof, 1.0)
    err = np.sqrt(inflate / a2)
    # at low S/N the chi^2 curve is far from a parabola (ingress and egress make it V-like):
    # take the Delta chi^2 = inflate interval read off the curve when it is wider
    above = chi2 - chi2[i] > inflate
    left, right = np.flatnonzero(above[:i]), np.flatnonzero(above[i:])
    if left.size and right.size:
        err = max(err, 0.5 * (grid[i + right[0]] - grid[left[-1]]))
    return grid[i] - a1 / (2 * a2), err, dchi2[i], depth, edge, j, share, len(parts)


def time_groups(time, flux, template, period, t0, duration, epochs, offsets, has_data, terms, k,
                stretches, fine_step, cadence, min_dchi2=25.0, null_ratio=1.5):
    """One row per group of k transits: offset from the ephemeris, its error and a flag.

    Flags: ok / weak (below min_dchi2 or not null_ratio above the mirrored-flux
    null) / single (one transit carries the detection) / edge / low_coverage.
    """
    rows = []
    for members in make_groups(epochs, has_data, k):
        min_members = max(2, int(np.ceil(0.5 * len(members)))) if len(members) > 1 else 1
        curve = _curve(terms["A"], terms["B"], members, min_members)
        null = _curve(terms["A"], terms["B"], members, min_members, sign=-1.0)
        j, g = np.unravel_index(np.argmax(curve), curve.shape)
        n = epochs[members]
        row = {"epoch": float(n.mean()), "epoch_first": int(n.min()), "epoch_last": int(n.max()),
               "n_transits": len(members), "stretch": stretches[j], "offset_coarse": offsets[g],
               "dchi2_coarse": curve[j, g], "dchi2_null": null.max(), "offset": np.nan, "offset_err": np.nan,
               "dchi2": np.nan, "depth": np.nan, "max_share": np.nan, "n_used": 0,
               "beta": float(np.median(terms["beta"][members, j])), "flag": "low_coverage"}
        if curve[j, g] > 0:
            shapes = [lambda dt, s=s: (1.0 - template(dt, s)) / template.depth for s in stretches]
            off, err, dchi2, depth, edge, js, share, n_used = _refine(
                time, flux, shapes, terms["sigma"][members], terms["beta"][members], t0 + n * period, offsets[g], max(stretches) * duration, fine_step, cadence)
            row.update(offset=off, offset_err=err, dchi2=dchi2, depth=depth, stretch=stretches[js],
                       max_share=share, n_used=n_used)
            if edge or g in (0, len(offsets) - 1):
                row["flag"] = "edge"
            elif not np.isfinite(err) or dchi2 < min_dchi2 or row["dchi2_coarse"] < null_ratio * row["dchi2_null"]:
                row["flag"] = "weak"
            elif len(members) > 1 and share > 0.5 + 0.5 / len(members):
                row["flag"] = "single"
            else:
                row["flag"] = "ok"
        row["_curve"] = curve[j]
        rows.append(row)
    return pd.DataFrame(rows)


def flag_group_displaced(groups, offsets, duration, n_neighbours=2):
    """Group counterpart of measure_oc.flag_displaced, on the offsets from the ephemeris.

    A group far (> 2 durations) from its neighbours, or from the main level, is
    "gap_alias" when the group has no data at the expected offset, and
    "second_event" when there is a significant dip there too (two events in the
    window, e.g. both eclipses of a binary). Otherwise it stays "ok" and is
    marked `displaced`: what the project is looking for.
    """
    groups["displaced"] = False
    ok = groups[groups.flag == "ok"]
    if len(ok) < 2 * n_neighbours:
        return
    off = ok.offset.values
    main_level = np.median(off)

    def check(i, expected):
        g = int(np.argmin(np.abs(offsets - expected)))
        width = max(1, int(0.25 * duration / (offsets[1] - offsets[0])))
        level = groups.at[i, "_curve"][max(g - width, 0):g + width + 1]
        if not np.any(level > 0):
            return "gap_alias"
        return "second_event" if level.max() >= 25 else None

    for k, i in enumerate(ok.index):
        neighbours = np.r_[off[max(k - n_neighbours, 0):k], off[k + 1:k + 1 + n_neighbours]]
        expected = np.median(neighbours)
        if abs(off[k] - expected) > 2 * duration:
            verdict = check(i, expected)
            if verdict:
                groups.at[i, "flag"] = verdict
            else:
                groups.at[i, "displaced"] = True
        elif abs(off[k] - main_level) > 2 * duration and check(i, main_level) == "second_event":
            groups.at[i, "flag"] = "second_event"


def measure_grouped(time, flux, flux_flat, template, period, t0, duration, sizes=GROUP_SIZES,
                    stretches=(0.7, 1.0, 1.4), coarse_step=None, fine_step=None, cadence=None,
                    min_groups=4, min_frac_ok=0.6):
    """Group timing at the smallest group size from `sizes` that works.

    A size works when at least `min_groups` groups and `min_frac_ok` of all
    groups are "ok". Returns (groups DataFrame, chosen k or None, per-size
    table of n_groups / n_ok, offsets grid). Without a working size the
    largest size is returned with k None.
    """
    cadence = cadence or np.median(np.diff(time))
    coarse_step = coarse_step or cadence / 2
    fine_step = fine_step or max(0.25 / 1440, duration / 400)
    epochs, offsets, has_data, terms = epoch_terms(time, flux, flux_flat, template, period, t0, duration,
                                                   stretches, coarse_step, cadence)
    tried, result = [], None
    for k in sizes:
        if has_data.sum() < min_groups * k:
            break
        groups = time_groups(time, flux, template, period, t0, duration, epochs, offsets, has_data, terms,
                             k, stretches, fine_step, cadence)
        n_ok = int((groups.flag == "ok").sum())
        tried.append({"k": k, "n_groups": len(groups), "n_ok": n_ok})
        result = (groups, k)
        if n_ok >= min_groups and n_ok >= min_frac_ok * len(groups):
            return groups, k, pd.DataFrame(tried), offsets
    if result is None:
        return pd.DataFrame(), None, pd.DataFrame(tried), offsets
    return result[0], None, pd.DataFrame(tried), offsets
