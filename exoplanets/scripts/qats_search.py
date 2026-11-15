"""QATS search for planets whose single transits are too weak to see (ttv.qats), star by star.

    .venv/bin/python scripts/qats_search.py star <kic> [--rho 1.0] [--eb] [--inject P,depth_ppm,b,A_d,Pttv_d,t0]
    .venv/bin/python scripts/qats_search.py sample samples/<list>.csv --name <name> [--workers 4]

Per star: the Kepler PDC light curve (cache), flattened for the noise level; the matched filter
of ttv.single_events.find_events gives the signed S/N series for 1.5-24 h; the common-mode
intervals (results/single_events/nokoi_quiet2/veto_combined.csv, 216) and the surroundings of events flagged
step / outlier are blanked; ttv.qats.search on dips and on bumps for P = 10-300 d (spacing window
+-5%), durations 0.25-1.5 x the circular central duration (DR25 density). The best dip sequence
is traced back (transit times, per-transit S/N).
Sample mode writes one JSON line per star to results/qats/<name>/summary.jsonl (resumable):
best dip and best bump statistic, their period, duration, number of transits, and the best
statistic per period for dips and bumps.
"""
import argparse
import json
import signal
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

FRAC = 0.05
VETO = ROOT / "results" / "single_events" / "nokoi_quiet2" / "veto_combined.csv"     # all 216 common-mode intervals


def inject(time, flux, P, depth_ppm, b, amp, pttv, t0, rho=1.0):
    from ttv.model import template_from_duration
    from ttv.qats import circular_duration_h
    k = np.sqrt(depth_ppm * 1e-6)
    a_rs = 215.03 * (rho * (P / 365.25) ** 2) ** (1 / 3)
    dur = P / np.pi * np.arcsin(min(1.0, np.sqrt((1 + k) ** 2 - b**2) / a_rs))
    tm = template_from_duration(200.0, dur, depth_ppm * 1e-6, b)
    n = np.arange(int(np.ceil((time.max() - t0) / P)) + 1)
    lin = t0 + n * P
    tn = lin + amp * np.sin(2 * np.pi * lin / pttv)
    flux = flux.copy()
    for t in tn:
        near = np.abs(time - t) < dur
        flux[near] *= 1.0 - (1.0 - tm(time[near] - t)) * (depth_ppm * 1e-6) / tm.depth
    return flux, tn, dur * 24


def star_prep(kic, rho=1.0, eb=False, injection=None):
    """Signed matched-filter S/N series of a star on a uniform grid (ttv.qats.prepare), with the
    common-mode intervals and the surroundings of step / outlier events blanked; also the events
    and, for an injection, the true transit times."""
    from ttv.eclipses import eclipse_mask_from_data, villanova_ephemeris
    from ttv.lightcurve import flatten, load_kepler
    from ttv.qats import blank, prepare
    from ttv.single_events import find_events
    lc = load_kepler(kic, keep_fits=False)
    time, flux = lc["time"], lc["flux"]
    truth = None
    if isinstance(injection, dict):              # explicit transit times (scripts/inject_qats.py)
        from ttv.model import template_from_duration
        dur = injection["duration_h"] / 24
        tm = template_from_duration(200.0, dur, injection["depth_ppm"] * 1e-6, injection["b"])
        flux = flux.copy()
        for t in injection["times"]:
            near = np.abs(time - t) < dur
            flux[near] *= 1.0 - (1.0 - tm(time[near] - t)) * (injection["depth_ppm"] * 1e-6) / tm.depth
        truth = dict(times=np.asarray(injection["times"]), duration_h=injection["duration_h"])
    elif injection is not None:
        flux, tn, dh = inject(time, flux, *injection, rho=rho)
        truth = dict(times=tn, duration_h=dh)
    flat = flatten(time, flux, window_days=1.0)
    mask = eclipse_mask_from_data(time, flux, villanova_ephemeris(kic)) if eb else None
    events, _, series = find_events(time, flux, flat, mask=mask, return_series=True, signed=True)
    intervals = []
    if VETO.exists():
        v = pd.read_csv(VETO)
        intervals += list(zip(v.start, v.end))
    if len(events):
        junk = events[events.flag.isin(["step", "outlier"])]
        for _, e in junk.iterrows():
            t = e.tc if np.isfinite(e.tc) else e.t0_coarse
            w = max(1.0, 3 * e.duration_h / 24)
            intervals.append((t - w, t + w))
    return blank(prepare(series), intervals), events, truth


def run_star(kic, rho=1.0, eb=False, injection=None, periods=None, frac=FRAC, detail=True, method="smooth",
             wmax=1.0, eps_dur=1 / 3, pmin=20.0, pmax=300.0, focus=None):
    from ttv import qats
    prep, events, truth = star_prep(kic, rho, eb, injection)
    if method == "smooth":
        prep = qats.thin(prep, 2)
        periods = qats.smooth_period_grid(pmin, pmax, frac, wmax) if periods is None else periods
        kw = dict(frac=frac, wmax=wmax, eps_dur=eps_dur)
        dips = qats.smooth_search(prep, periods, rho_sun=rho, **kw)
        bumps = qats.smooth_search(prep, periods, rho_sun=rho, sign=-1.0, **kw)
        seq = lambda b: qats.smooth_sequence(prep, b["period"], b["duration_h"], b["m"], **kw)
    else:
        periods = qats.period_grid(pmin, pmax, frac) if periods is None else periods
        dips = qats.search(prep, periods, frac, rho)
        bumps = qats.search(prep, periods, frac, rho, sign=-1.0)
        seq = lambda b: qats.sequence(prep, b["period"], b["duration_h"], b["m"], frac)
    best = max(dips, key=lambda r: r["snr"]) if dips else None
    bump = max(bumps, key=lambda r: r["snr"]) if bumps else None
    per_p = lambda rows: [max([r["snr"] for r in rows if r["period"] == P] or [np.nan]) for P in periods]
    out = dict(kic=int(kic), rho=rho, n_events=int(len(events)),
               n_ok7=int(((events.flag == "ok") & (events.snr >= 7)).sum()) if len(events) else 0,
               best=best, bump=bump, periods=[round(float(p), 4) for p in periods],
               dip_curve=[round(x, 2) for x in per_p(dips)], bump_curve=[round(x, 2) for x in per_p(bumps)],
               # every (period index, duration, M, statistic) for the calibration of the noise level
               dip_rows=[[int(np.argmin(np.abs(periods - r["period"]))), r["duration_h"], r["m"], round(r["snr"], 2)]
                         for r in dips],
               bump_rows=[[int(np.argmin(np.abs(periods - r["period"]))), r["duration_h"], r["m"], round(r["snr"], 2)]
                          for r in bumps])
    if detail and best is not None:
        res = seq(best)
    if detail and best is not None and res is not None:
        t, s, has = res
        out["sequence"] = dict(times=[round(x, 4) for x in t], snr=[round(x, 2) for x in s], has=[bool(x) for x in has])
    if focus is not None:                        # the best sequence near a given period (controls)
        near = [r for r in dips if abs(r["period"] - focus) <= max(1.0, 0.05 * focus)]
        if near:
            f = max(near, key=lambda r: r["snr"])
            res = seq(f)
            t, s_, has = res if res is not None else ([], [], [])
            out["focus"] = dict(f, times=[round(x, 4) for x in t], snr_each=[round(x, 2) for x in s_],
                                has=[bool(x) for x in has],
                                bump_near=max([r["snr"] for r in bumps if abs(r["period"] - focus) <= max(1.0, 0.05 * focus)]
                                              or [np.nan]))
    if truth is not None:
        out["truth"] = dict(times=[round(x, 4) for x in truth["times"]], duration_h=truth["duration_h"])
    return out


def rho_of(row):
    mass = 10 ** (row.logg - 4.438) * row.radius ** 2
    return float(mass / row.radius ** 3)


def _timeout(signum, frame):
    raise TimeoutError("star took too long")


def work(args):
    kic, rho, eb = args
    signal.signal(signal.SIGALRM, _timeout)
    signal.alarm(1800)
    try:
        return run_star(kic, rho, eb, detail=True), None
    except Exception:                                            # noqa: BLE001
        return None, f"KIC {kic}: {traceback.format_exc(limit=3)}"
    finally:
        signal.alarm(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["star", "sample"]); ap.add_argument("target")
    ap.add_argument("--rho", type=float, default=1.0); ap.add_argument("--eb", action="store_true")
    ap.add_argument("--inject"); ap.add_argument("--name"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.mode == "star":
        inj = tuple(float(x) for x in a.inject.split(",")) if a.inject else None
        r = run_star(int(a.target), a.rho, a.eb, inj)
        print(json.dumps({k: v for k, v in r.items() if not k.endswith(("curve", "rows")) and k != "periods"}))
        return
    stars = pd.read_csv(a.target)
    if a.limit:
        stars = stars.head(a.limit)
    out = ROOT / "results" / "qats" / (a.name or Path(a.target).stem)
    out.mkdir(parents=True, exist_ok=True)
    f = out / "summary.jsonl"
    done = set()
    if f.exists():
        done = {json.loads(x)["kic"] for x in f.read_text().splitlines() if x.strip()}
    todo = [(int(r.kic), rho_of(r), bool(r.get("eb", 0))) for _, r in stars.iterrows() if int(r.kic) not in done]
    print(f"{len(todo)} stars to do ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(a.workers) as ex, open(f, "a") as fh, open(out / "errors.log", "a") as fe:
        futs = [ex.submit(work, t) for t in todo]
        for i, fu in enumerate(as_completed(futs)):
            r, err = fu.result()
            if err:
                fe.write(err + "\n"); fe.flush()
                continue
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if (i + 1) % 50 == 0:
                print(f"{i + 1}/{len(todo)}", flush=True)


if __name__ == "__main__":
    main()
