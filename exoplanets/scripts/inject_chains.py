"""Injection-recovery test of the stage-3 search (single events + variable-period chains): the
sensitivity map of stage 7.

    .venv/bin/python scripts/inject_chains.py nokoi_quiet --n 2400 --workers 4

Each trial takes a random star of samples/<name>.csv (light curve from the cache), multiplies its
flux by transits of a planet with a sinusoidal transit-timing variation and runs the search exactly
as scripts/single_events.py does: flatten, find_events, the common-mode veto, link_events. Drawn per
trial (seeded by the trial number, so a rerun repeats it):
- period P log-uniform 20-500 d (>= 3 transits fit into the 4 years only below ~490 d);
- depth log-uniform 100-3000 ppm; impact parameter b uniform 0-0.9;
- duration from P, b and the star's density (DR25 radius and log g; circular orbit);
- TTV: amplitude A = 0 for a fifth of the trials, else log-uniform 0.02-2 d; period log-uniform
  3P-3000 d; random phase. Transit n is at t0 + nP + A sin(2 pi (t0 + nP) / P_ttv + phi).
Recovered: a chain with >= 3 members on distinct injected transits (within half a duration + 0.05 d),
at least 2/3 of its members injected, on a star that is neither dirty (> 40 ok events outside the
chain) nor noisy
(> 40 outlier + step events), i.e. what vet_chains.py would pass on to the FAP test and the eye.
Rolling-band and channel checks are left out: they need the archive flags, and an injected planet
lands on flagged days at random. One row per trial goes to
results/single_events/injection_<name>/trials.csv (resumable).
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

VETO_MAX_SNR = 50.0      # as scripts/single_events.py
SPAN = (120.0, 1592.0)   # BKJD covered by Kepler Q0-Q17


def draw(i, stars, seed):
    rng = np.random.default_rng([seed, i])
    s = stars.iloc[rng.integers(len(stars))]
    period = float(np.exp(rng.uniform(np.log(20), np.log(500))))
    depth = float(np.exp(rng.uniform(np.log(100e-6), np.log(3000e-6))))
    b = float(rng.uniform(0, 0.9))
    mass = 10 ** (s.logg - 4.438) * s.radius ** 2
    a_rs = 215.03 * mass ** (1 / 3) * (period / 365.25) ** (2 / 3) / s.radius
    k = np.sqrt(depth)
    duration = period / np.pi * np.arcsin(min(1.0, np.sqrt((1 + k) ** 2 - b ** 2) / a_rs))
    amp = 0.0 if rng.uniform() < 0.2 else float(np.exp(rng.uniform(np.log(0.02), np.log(2.0))))
    p_ttv = float(np.exp(rng.uniform(np.log(3 * period), np.log(3000))))
    return {"trial": i, "name": s["name"], "kic": int(s.kic), "radius": s.radius, "period": period,
            "depth_ppm": depth * 1e6, "rp_earth": k * s.radius * 109.1, "b": b, "duration_h": duration * 24,
            "ttv_amp_d": amp, "ttv_period": p_ttv, "ttv_phase": float(rng.uniform(0, 2 * np.pi)),
            "t0": SPAN[0] + float(rng.uniform(0, period))}


def transit_times(p):
    n = np.arange(int(np.ceil((SPAN[1] - p["t0"]) / p["period"])) + 1)
    lin = p["t0"] + n * p["period"]
    return lin + p["ttv_amp_d"] * np.sin(2 * np.pi * lin / p["ttv_period"] + p["ttv_phase"])


def trial(p, veto):
    from ttv.chains import link_events
    from ttv.lightcurve import flatten, load_kepler
    from ttv.model import template_from_duration
    from ttv.single_events import find_events
    lc = load_kepler(p["kic"])
    time, flux = lc["time"], lc["flux"].copy()
    dur = p["duration_h"] / 24
    tm = template_from_duration(200.0, dur, p["depth_ppm"] * 1e-6, p["b"])
    tn = transit_times(p)
    for t in tn:
        near = np.abs(time - t) < dur
        flux[near] *= 1.0 - (1.0 - tm(time[near] - t)) * (p["depth_ppm"] * 1e-6) / tm.depth
    expected = max(dur / np.median(np.diff(time)), 1.0)
    covered = np.array([np.sum(np.abs(time - t) < dur / 2) >= 0.5 * expected for t in tn])
    flat = flatten(time, flux, window_days=1.0)
    events, n_bumps, series = find_events(time, flux, flat, return_series=True)
    if len(events):
        t = np.where(np.isfinite(events.tc), events.tc, events.t0_coarse)
        common = np.any((t[:, None] >= veto[0]) & (t[:, None] < veto[1]), axis=1) & (events.snr < VETO_MAX_SNR)
        events.loc[common, "flag"] = "common"
    chains = link_events(events, time=time, snr_series=series) if len(events) else pd.DataFrame()
    win = dur / 2 + 0.05

    def match(times):
        """Index of the injected transit each time falls on, -1 for none."""
        d = np.abs(np.asarray(times)[:, None] - tn[None, :])
        j = d.argmin(axis=1)
        return np.where(d[np.arange(len(j)), j] < win, j, -1)

    ok = events[events.flag == "ok"] if len(events) else events
    hit = match(ok.tc.values) if len(ok) else np.array([], dtype=int)
    any_ev = events[np.isfinite(events.tc)] if len(events) else events
    hit_any = match(any_ev.tc.values) if len(any_ev) else np.array([], dtype=int)
    flags_on_injected = (any_ev.flag.values[hit_any >= 0] if len(any_ev) else [])
    best = None
    for _, c in chains.iterrows():
        m = match([float(x) for x in str(c.tc).split()])
        n_inj = len(set(m[m >= 0]))
        if n_inj >= 3 and n_inj >= 2 / 3 * len(m) and (best is None or n_inj > best[0]):
            best = (n_inj, c)
    n_junk = int(events.flag.isin(["outlier", "step"]).sum()) if len(events) else 0
    out = dict(p, n_transits=len(tn), n_covered=int(covered.sum()), n_ok_injected=len(set(hit[hit >= 0])),
               n_ok_star=int(len(ok)), n_junk_star=n_junk,
               n_common_injected=int(np.sum(np.asarray(flags_on_injected) == "common")),
               n_outlier_injected=int(np.sum(np.isin(flags_on_injected, ["outlier", "step"]))),
               chain=best is not None,
               chain_n_injected=best[0] if best else 0,
               chain_period=float(best[1].period) if best else np.nan,
               chain_oc_rms_dur=float(best[1].oc_rms_dur) if best else np.nan,
               chain_n_absent=int(best[1].n_absent) if best else -1)
    out["recovered"] = bool(out["chain"] and len(ok) - out["chain_n_injected"] <= 40 and n_junk <= 40)
    out["error"] = ""
    return out


COLS = ["trial", "name", "kic", "radius", "period", "depth_ppm", "rp_earth", "b", "duration_h", "ttv_amp_d",
        "ttv_period", "ttv_phase", "t0", "n_transits", "n_covered", "n_ok_injected", "n_ok_star", "n_junk_star",
        "n_common_injected", "n_outlier_injected", "chain", "chain_n_injected", "chain_period", "chain_oc_rms_dur",
        "chain_n_absent", "recovered", "error"]


def work(args):
    p, veto = args
    try:
        return trial(p, veto), None
    except Exception as exc:          # noqa: BLE001 - one bad trial must not stop the run
        return dict(p, error=repr(exc)[:200]), repr(exc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--n", type=int, default=2400)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--veto", default=str(ROOT / "results/single_events/nokoi_quiet/veto_combined.csv"))
    args = ap.parse_args()
    stars = pd.read_csv(ROOT / "samples" / f"{args.name}.csv").drop_duplicates("kic").reset_index(drop=True)
    out_dir = ROOT / "results" / "single_events" / f"injection_{args.name}"
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "trials.csv"
    done = set(pd.read_csv(path).trial) if path.exists() else set()
    v = pd.read_csv(args.veto)
    veto = (v.start.values, v.end.values)
    todo = [draw(i, stars, args.seed) for i in range(args.n) if i not in done]
    print(f"{len(todo)} trials to run ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        futs = [pool.submit(work, (p, veto)) for p in todo]
        for k, fut in enumerate(as_completed(futs), 1):
            row, err = fut.result()
            pd.DataFrame([row]).reindex(columns=COLS).to_csv(path, mode="a", header=not path.exists(), index=False, float_format="%.6g")
            if err or k % 50 == 0:
                print(f"[{k}/{len(todo)}] trial {row['trial']}: {'ERROR ' + err if err else ''}", flush=True)


if __name__ == "__main__":
    main()
