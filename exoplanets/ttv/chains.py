"""Linking single events of one star into chains with a variable period.

A planet whose transits drift by days still transits roughly every P: the
spacings of its events are close to integer multiples of P, within a
fraction `tol` of P (circumbinary planets: a few per cent). Two events of
similar depth and duration seed a chain for every trial number m of
periods between them; the chain is extended both ways by the compatible
event nearest to the next expected time (up to `max_skip` periods ahead,
for data gaps), then refitted with a linear ephemeris over integer epochs.
QATS (Carter & Agol 2013) solves the same problem exactly on the light
curve; this is the cheap version on a short list of events. Durations may differ by up to
4x between linked events: those of circumbinary planets change from transit to transit, and
the fitted duration of an event is only good to a grid step (Kepler-16 b: 4-16 h).

For every chain the epochs without an event are checked against the data:
a "covered" missing epoch has data around its expected time and no event,
which counts against the chain (a real planet may still be below
threshold there, or the transit may have stopped, as for Kepler-413 b).
"""

import numpy as np
import pandas as pd


def _compatible(depth, dur, i, j, depth_ratio, dur_ratio):
    """Events i (int or array) and j: depths within depth_ratio, durations within dur_ratio."""
    r_depth = np.maximum(depth[i], depth[j]) / np.maximum(np.minimum(depth[i], depth[j]), 1e-9)
    r_dur = np.maximum(dur[i], dur[j]) / np.minimum(dur[i], dur[j])
    return (r_depth <= depth_ratio) & (r_dur <= dur_ratio)


def _extend(tc, depth, dur, members, period, tol, max_skip, direction, depth_ratio, dur_ratio):
    idx = np.arange(len(tc))
    while True:
        last = members[-1] if direction > 0 else members[0]
        best = None
        for q in range(1, max_skip + 1):
            target = tc[last] + direction * q * period
            cand = idx[(np.abs(tc - target) <= tol * period) & ~np.isin(idx, members)]
            cand = cand[_compatible(depth, dur, cand, last, depth_ratio, dur_ratio)]
            if len(cand):
                best = int(cand[np.argmin(np.abs(tc[cand] - target))])
                break
        if best is None:
            return members
        members = members + [best] if direction > 0 else [best] + members


def link_events(events, time=None, snr_series=None, min_period=10.0, tol=0.1, max_skip=8, max_m=8, min_members=3,
                depth_ratio=2.0, dur_ratio=4.0, max_missing_ratio=2.0, weak_snr=3.5, max_events=60):
    """Chains of >= min_members "ok" events. Returns a DataFrame, one row per chain, with the
    member times, the mean period, the rms of the O-C (days and in units of the mean duration)
    and epochs. The same events at m and k*m periods apart are one chain, kept at the longest
    period (sub-multiples imply missing transits that are not there).
    time: the cadences that were searched. With it, every chain gets n_missing_covered (epochs with
    data but no event, missing_epochs) and n_missing_gap. snr_series (from find_events): a covered
    miss counts as absent only when the matched filter at the chain's duration has no peak above
    weak_snr within the tolerance window (a planet at S/N ~ 7 per transit has many transits just
    below the event threshold, and those are not evidence against it; circumbinary planets also
    skip transits as their orbit precesses, e.g. Kepler-64 b: 5 absent epochs for 3 events).
    Chains with more absent epochs than max_missing_ratio x events are dropped before chains that are subsets of a longer
    one are (otherwise a short period that picks up one stray event swallows the real chain).
    Only the max_events strongest events are linked: the cost grows as the square of their number
    (an eclipsing triple whose eclipses drift out of the mask gives hundreds, and took hours)."""
    ev = events[events.flag == "ok"].nlargest(max_events, "snr").sort_values("tc").reset_index(drop=True)
    tc, depth, dur_h = ev.tc.values, ev.depth_ppm.values, ev.duration_h.values
    chains = {}
    for i in range(len(ev)):
        for j in range(i + 1, len(ev)):
            if not _compatible(depth, dur_h, i, j, depth_ratio, dur_ratio):
                continue
            gap = tc[j] - tc[i]
            for m in range(1, max_m + 1):
                period = gap / m
                if period < min_period:
                    break
                members = _extend(tc, depth, dur_h, [i, j], period, tol, max_skip, +1, depth_ratio, dur_ratio)
                members = _extend(tc, depth, dur_h, members, period, tol, max_skip, -1, depth_ratio, dur_ratio)
                if len(members) < min_members:
                    continue
                t = tc[members]
                n = np.round((t - t[0]) / period).astype(int)
                if len(np.unique(n)) < len(n):
                    continue
                p, t0 = np.polyfit(n, t, 1)
                oc = t - (t0 + p * n)
                if np.max(np.abs(oc)) > tol * p * max(1, n.max() - n.min()) ** 0.5 or p < min_period:
                    continue
                key = tuple(sorted(members))
                if key in chains and chains[key]["period"] >= p:
                    continue                 # the same events at a longer period: no implied missing transits
                dur = ev.loc[members, "duration_h"].mean() / 24
                chains[key] = {"members": key, "n_events": len(key), "period": p, "t0": t0,
                               "epochs": tuple(int(x) for x in n), "tc": tuple(float(x) for x in t),
                               "oc_rms_d": float(np.std(oc)), "oc_max_d": float(np.max(np.abs(oc))),
                               "oc_rms_dur": float(np.std(oc) / dur),
                               "depth_ppm": float(ev.loc[members, "depth_ppm"].median()),
                               "duration_h": float(dur * 24), "snr_min": float(ev.loc[members, "snr"].min())}
    rows = list(chains.values())
    if time is not None:
        for r in rows:
            miss = missing_epochs(r, time, tol=tol)
            r["n_missing_covered"] = sum(m[2] for m in miss)
            r["n_missing_gap"] = sum(not m[2] for m in miss)
            r["n_absent"] = r["n_missing_covered"]
            if snr_series:
                d = min(snr_series, key=lambda x: abs(np.log(x / r["duration_h"])))
                grid, snr = snr_series[d]
                r["n_absent"] = sum(1 for n, t_exp, cov in miss if cov and not np.any(
                    snr[(grid > t_exp - 0.5 * tol * r["period"]) & (grid < t_exp + 0.5 * tol * r["period"])] >= weak_snr))
        rows = [r for r in rows if r["n_absent"] <= max_missing_ratio * r["n_events"]]
    rows = [r for r in rows if not any(set(r["members"]) < set(o["members"]) for o in rows)]
    out = pd.DataFrame(rows)
    if not out.empty:
        keys = ["n_events", "n_absent", "oc_rms_d"] if time is not None else ["n_events", "oc_rms_d"]
        out = out.sort_values(keys, ascending=[False] + [True] * (len(keys) - 1)).reset_index(drop=True)
        out["members"] = [" ".join(str(m) for m in x) for x in out.members]
        out["epochs"] = [" ".join(str(m) for m in x) for x in out.epochs]
        out["tc"] = [" ".join(f"{m:.4f}" for m in x) for x in out.tc]
    return out


def missing_epochs(chain, time, tol=0.1, min_frac=0.8, cadence=None):
    """Epochs inside the data span without a member: (epoch, expected time, covered), where
    covered means at least min_frac of the cadences within +-tol*P/2 of the expected time exist."""
    cadence = cadence or np.median(np.diff(time))
    p, t0 = chain["period"], chain["t0"]
    n_lo = int(np.ceil((time.min() - t0) / p))
    n_hi = int(np.floor((time.max() - t0) / p))
    out = []
    half = 0.5 * tol * p
    for n in range(n_lo, n_hi + 1):
        if n in chain["epochs"]:
            continue
        t_exp = t0 + n * p
        lo, hi = np.searchsorted(time, [t_exp - half, t_exp + half])          # time is sorted
        covered = hi - lo >= min_frac * 2 * half / cadence
        out.append((n, t_exp, bool(covered)))
    return out
