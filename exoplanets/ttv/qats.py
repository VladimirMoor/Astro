"""Quasi-periodic transit search (QATS; Carter & Agol 2013) on the matched-filter series.

A planet whose transits are each too weak to be seen alone (S/N < 7 per transit, the
threshold of ttv.single_events) is found by adding them up. A fixed-period search (BLS) adds
them on a strict period, which fails when the transits drift by hours to days. QATS adds
them along the best sequence of transit times t_1 < t_2 < ... < t_M whose spacings all lie
in [P (1 - frac), P (1 + frac)], with the first transit within P (1 + frac) of the start of
the data and the last within P (1 + frac) of its end (no transit missed at either end).

The signal at each trial time is the red-noise-normalised S/N of a free-depth transit of one
duration (ttv.single_events.find_events(..., return_series=True, signed=True)), clipped to
+-CAP so that a single deep event (an eclipse, a Kepler systematic) cannot carry a sequence.
For a fixed M the best sum is a dynamic programme:
    best_1(i) = s(i)                        for i <= b (first transit near the start)
    best_m(i) = s(i) + max_{i-b <= j <= i-a} best_{m-1}(j)
    S_M      = max_{i >= N-1-b} best_M(i)     (last transit near the end)
with a, b the spacing limits in grid steps; the window maximum is a running maximum
(scipy maximum_filter1d), so a whole (period, duration) costs O(N M). Every M is tried; the
statistic is S_M / sqrt(M_data) with M_data = M x (fraction of the grid with data): the S/N
of the summed transits when all have the same depth. Gaps carry s = 0.
The same search on -s (bumps) gives the false-alarm level, star by star.
"""

import numpy as np
from scipy.ndimage import maximum_filter1d

NEG = -1e30
CAP = 7.0


def window_max(B, a, b):
    """out[i] = max(B[i-b : i-a+1]); NEG where the window is empty."""
    w = b - a + 1
    F = maximum_filter1d(B, size=w, mode="constant", cval=NEG, origin=-(w // 2))   # F[k] = max(B[k:k+w])
    out = np.full_like(B, NEG)
    if b < len(B):
        out[b:] = F[:len(B) - b]
    hi = min(b, len(B))
    if a < hi:                                   # i < b: the window is cut at 0, [0, i-a]
        out[a:hi] = np.maximum.accumulate(B[:hi - a])
    return out


def qats_curve(s, a, b, keep=False):
    """Best sum S_M for every feasible M. Returns (M, S_M, stack of best_m arrays if keep)."""
    N = len(s)
    best = np.full(N, NEG)
    best[:min(b + 1, N)] = s[:min(b + 1, N)]
    ms, Ss, stack = [], [], []
    m = 1
    lo = max(0, N - 1 - b)
    while True:
        if keep:
            stack.append(best.astype(np.float32))
        S = best[lo:].max()
        if S > NEG / 2:
            ms.append(m); Ss.append(S)
        prev = window_max(best, a, b)
        ok = prev > NEG / 2
        if not ok.any():
            break
        best = np.where(ok, s + prev, NEG)
        m += 1
    return np.array(ms), np.array(Ss), stack


def backtrack(stack, a, b, m):
    """Grid indices of the best sequence of m transits (stack from qats_curve(keep=True))."""
    N = len(stack[0])
    lo = max(0, N - 1 - b)
    i = lo + int(np.argmax(stack[m - 1][lo:]))
    idx = [i]
    for k in range(m - 1, 0, -1):
        B = stack[k - 1]
        j0, j1 = max(0, i - b), i - a
        j = j0 + int(np.argmax(B[j0:j1 + 1]))
        idx.append(j)
        i = j
    return np.array(idx[::-1])


def prepare(series, cap=CAP):
    """{duration_h: (grid, signed snr)} -> {duration_h: dict(t0, step, s, has)} on a uniform grid."""
    out = {}
    for dh, (g, v) in series.items():
        g, v = np.asarray(g), np.asarray(v)
        if len(g) < 100:
            continue
        step = float(np.median(np.diff(g)))
        i = np.round((g - g[0]) / step).astype(int)
        s = np.zeros(i[-1] + 1)
        has = np.zeros(i[-1] + 1, dtype=bool)
        s[i] = np.clip(np.nan_to_num(v), -cap, cap)
        has[i] = True
        out[dh] = dict(t0=float(g[0]), step=step, s=s, has=has)
    return out


def blank(prep, intervals):
    """No signal (and no data) inside the (start, end) intervals: common-mode systematics, junk events."""
    for d in prep.values():
        t = d["t0"] + d["step"] * np.arange(len(d["s"]))
        for lo, hi in intervals:
            m = (t >= lo) & (t < hi)
            d["s"][m] = 0.0
            d["has"][m] = False
    return prep


def period_grid(pmin=10.0, pmax=300.0, frac=0.05):
    """Spacing windows [P(1-frac), P(1+frac)] that overlap by half."""
    n = int(np.ceil(np.log(pmax / pmin) / np.log(1 + frac))) + 1
    return pmin * (1 + frac) ** np.arange(n)


def circular_duration_h(period, rho_sun=1.0):
    """Central-transit duration of a circular orbit (hours) around a star of density rho (solar)."""
    a_rs = 215.03 * (rho_sun * (period / 365.25) ** 2) ** (1 / 3)
    return period / np.pi * np.arcsin(min(1.0, 1.0 / a_rs)) * 24


def search(prep, periods, frac=0.05, rho_sun=1.0, dur_range=(0.25, 1.5), sign=1.0, min_transits=3):
    """Best statistic per (period, duration). Returns a list of dicts."""
    rows = []
    for P in periods:
        tc = circular_duration_h(P, rho_sun)
        for dh, d in prep.items():
            if not dur_range[0] * tc <= dh <= dur_range[1] * tc:
                continue
            a = int(np.floor(P * (1 - frac) / d["step"]))
            b = int(np.ceil(P * (1 + frac) / d["step"]))
            if b >= len(d["s"]):
                continue
            fill = d["has"].mean()
            m, S, _ = qats_curve(sign * d["s"], a, b)
            if not len(m):
                continue
            n_data = m * fill
            snr = np.where(n_data >= min_transits, S / np.sqrt(np.maximum(n_data, 1.0)), -np.inf)
            k = int(np.argmax(snr))
            if np.isfinite(snr[k]):
                rows.append(dict(period=float(P), duration_h=float(dh), m=int(m[k]), snr=float(snr[k])))
    return rows


def sequence(prep, P, dh, m, frac=0.05, sign=1.0):
    """Transit times and per-transit S/N of the best sequence of m transits at (P, duration)."""
    d = prep[dh]
    a = int(np.floor(P * (1 - frac) / d["step"]))
    b = int(np.ceil(P * (1 + frac) / d["step"]))
    _, _, stack = qats_curve(sign * d["s"], a, b, keep=True)
    idx = backtrack(stack, a, b, m)
    return d["t0"] + d["step"] * idx, sign * d["s"][idx], d["has"][idx]


# ---------------------------------------------------------------------------------------------
# Smooth variant: the spacing itself may wander over [P - w, P + w], but two consecutive spacings
# differ by at most e grid steps. Real transit-timing variations are smooth (a sinusoid of
# amplitude A and period P_ttv changes the spacing by ~A (2 pi P / P_ttv)^2 per transit), so a
# planet keeps its large cumulative drift while noise loses most of its freedom (+-e steps per
# transit instead of +-w). State: (last spacing, last time); O(N W M) per (period, duration).

def thin(prep, k=2):
    """Every k-th grid point (step d/6 -> d/3 for k = 2): 4x faster smooth search, small loss."""
    out = {}
    for dh, d in prep.items():
        out[dh] = dict(t0=d["t0"], step=d["step"] * k, s=d["s"][::k].copy(), has=d["has"][::k].copy())
    return out


def smooth_curve(s, a, b, e, keep=False):
    """Best sum S_M (M >= 2) of sequences with spacings in [a, b] steps changing by <= e steps.

    Vectorised: best_m is kept as a (W, pad + N) array, column pad + i for time index i, with
    NEG in the padding; the shift of row k by its spacing a + k is a strided view of the flat
    array (row stride L - 1), so a step is one running maximum over rows and one add."""
    from numpy.lib.stride_tricks import as_strided
    N, W = len(s), b - a + 1
    if a >= N:
        return np.array([]), np.array([]), []
    s32 = s.astype(np.float32)
    pad = a + W
    L = pad + N
    item = np.dtype(np.float32).itemsize
    best = np.full((W, L), NEG, np.float32)
    # two transits: last at i, first at j = i - (a + k) in [0, b]
    for k in range(W):
        sp = a + k
        if sp >= N:
            continue
        i = np.arange(sp, min(N, b + 1 + sp))
        best[k, pad + i] = s32[i] + s32[i - sp]
    lo = pad + max(0, N - 1 - b)
    ms, Ss, stack = [], [], []
    m = 2
    while True:
        if keep:
            stack.append(best[:, pad:].copy())
        S = float(best[:, lo:].max())
        if S > NEG / 2:
            ms.append(m); Ss.append(S)
        G = best.copy()                                  # max over neighbouring spacings k +- e (rows)
        for dk in range(1, e + 1):
            np.maximum(G[dk:], best[:-dk], out=G[dk:])
            np.maximum(G[:-dk], best[dk:], out=G[:-dk])
        flat = G.ravel()
        V = as_strided(flat[pad - a:], shape=(W, N), strides=((L - 1) * item, item))   # V[k, i] = G[k, pad + i - a - k]
        new = np.full_like(best, NEG)
        np.add(V, s32[None, :], out=new[:, pad:])
        np.maximum(new, NEG, out=new)
        if not (new[:, pad:] > NEG / 2).any():
            break
        best = new
        m += 1
    return np.array(ms), np.array(Ss), stack


def _smooth_curve_loop(s, a, b, e, keep=False):
    """Reference implementation of smooth_curve (row by row), for tests."""
    N, W = len(s), b - a + 1
    s32 = s.astype(np.float32)
    best = np.full((W, N), NEG, np.float32)
    for k in range(W):                                   # two transits, the first within b of the start
        sp = a + k
        if sp >= N:
            continue
        i = np.arange(sp, min(N, b + 1 + sp))
        best[k, i] = s32[i] + s32[i - sp]
    lo = max(0, N - 1 - b)
    ms, Ss, stack = [], [], []
    m = 2
    while True:
        if keep:
            stack.append(best.copy())
        S = float(best[:, lo:].max())
        if S > NEG / 2:
            ms.append(m); Ss.append(S)
        G = maximum_filter1d(best, size=2 * e + 1, axis=0, mode="constant", cval=NEG)
        new = np.full_like(best, NEG)
        any_ok = False
        for k in range(W):
            sp = a + k
            if sp >= N:
                continue
            prev = G[k, :N - sp]
            ok = prev > NEG / 2
            if ok.any():
                any_ok = True
                new[k, sp:] = np.where(ok, s32[sp:] + prev, NEG)
        if not any_ok:
            break
        best = new
        m += 1
    return np.array(ms), np.array(Ss), stack


def smooth_backtrack(stack, a, b, e, m):
    """Grid indices of the best smooth sequence of m transits (stack[0] holds M = 2)."""
    N = stack[0].shape[1]
    lo = max(0, N - 1 - b)
    L = stack[m - 2][:, lo:]
    k, i = np.unravel_index(int(np.argmax(L)), L.shape)
    i += lo
    idx = [i]
    for mm in range(m - 1, 1, -1):
        j = i - (a + k)
        layer = stack[mm - 2]
        k0, k1 = max(0, k - e), min(layer.shape[0] - 1, k + e)
        k = k0 + int(np.argmax(layer[k0:k1 + 1, j]))
        idx.append(j)
        i = j
    idx.append(i - (a + k))
    return np.array(idx[::-1])


def smooth_window(P, frac=0.05, wmax=1.0):
    return min(frac * P, wmax)


def smooth_period_grid(pmin=10.0, pmax=300.0, frac=0.05, wmax=1.0):
    """Windows [P - w, P + w] that overlap by half."""
    out = [pmin]
    while out[-1] < pmax:
        out.append(out[-1] + smooth_window(out[-1], frac, wmax))
    return np.array(out)


def _limits(P, d, frac, wmax, eps_dur, dh):
    w = smooth_window(P, frac, wmax)
    a = int(np.floor((P - w) / d["step"]))
    b = int(np.ceil((P + w) / d["step"]))
    e = max(1, int(round(eps_dur * dh / 24 / d["step"])))
    return a, b, e


def smooth_search(prep, periods, frac=0.05, wmax=1.0, eps_dur=1 / 3, rho_sun=1.0, dur_range=(0.25, 1.5),
                  sign=1.0, min_transits=3):
    """Best smooth-sequence statistic per (period, duration). Returns a list of dicts."""
    rows = []
    for P in periods:
        tc = circular_duration_h(P, rho_sun)
        for dh, d in prep.items():
            if not dur_range[0] * tc <= dh <= dur_range[1] * tc:
                continue
            a, b, e = _limits(P, d, frac, wmax, eps_dur, dh)
            if b >= len(d["s"]):
                continue
            fill = d["has"].mean()
            m, S, _ = smooth_curve(sign * d["s"], a, b, e)
            if not len(m):
                continue
            n_data = m * fill
            snr = np.where(n_data >= min_transits, S / np.sqrt(np.maximum(n_data, 1.0)), -np.inf)
            k = int(np.argmax(snr))
            if np.isfinite(snr[k]):
                rows.append(dict(period=float(P), duration_h=float(dh), m=int(m[k]), snr=float(snr[k])))
    return rows


def smooth_sequence(prep, P, dh, m, frac=0.05, wmax=1.0, eps_dur=1 / 3, sign=1.0, max_bytes=3e8):
    """Transit times and per-transit S/N of the best smooth sequence of m transits (None if the
    trace back would need more than max_bytes)."""
    d = prep[dh]
    a, b, e = _limits(P, d, frac, wmax, eps_dur, dh)
    if 4.0 * (b - a + 1) * len(d["s"]) * m > max_bytes:        # every layer is kept for the trace back
        return None
    _, _, stack = smooth_curve(sign * d["s"], a, b, e, keep=True)
    idx = smooth_backtrack(stack, a, b, e, m)
    return d["t0"] + d["step"] * idx, sign * d["s"][idx], d["has"][idx]
