"""Injection-recovery of group timing in real Kepler light curves.

    .venv/bin/python scripts/inject_grouped.py fp_nt_only [--stars 20]

Takes stars of the sample whose KOI was too faint for per-transit timing, masks
their own KOI events, and injects shallow transits at a period not related to
the KOI, at a total S/N of 15, 25 and 40. Two O-C shapes: flat, and a step of
+0.6 d (14 h) half-way. Real noise, gaps and artefacts are what synthetic tests
lack. Writes results/<name>/injection_grouped.csv.
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from measure_grouped import prepare, run_grouped
from run_sample import _events, _sorted_events, eligible, mask_events
from ttv.lightcurve import flatten, gap_edge_mask, load_kepler
from ttv.model import TransitTemplate, template_from_duration
from ttv.timing import _robust_std

STEP = 0.6


def injected_model(period, duration, depth):
    """Transit of the given duration [d] and depth; rp is scaled until the template depth matches."""
    rp = np.sqrt(depth)
    for _ in range(3):
        a = period / (np.pi * duration) * np.sqrt((1 + rp) ** 2 - 0.25)
        model = TransitTemplate(period, rp, max(a, 2.0), 0.5)
        rp *= np.sqrt(depth / model.depth)
    return model


def star_records(kepid, koi_name, kois, period, t0):
    """All injections into one star. Runs in a worker process; kois: the star's KOIs (masked)."""
    rows = []
    star = argparse.Namespace(kepid=kepid, kepoi_name=koi_name)
    drop = mask_events([_sorted_events(*_events(k.koi_period, k.koi_time0bk, k.koi_duration / 24))
                        for k in kois.itertuples()])
    duration = 0.25 * (period / 20) ** (1 / 3)
    lc = load_kepler(int(star.kepid))
    keep = ~gap_edge_mask(lc["time"]) & ~drop(lc["time"])
    flat = flatten(lc["time"], lc["flux"], window_days=max(1.0, 4 * duration))[keep]
    sigma = _robust_std(flat)
    n_transits = np.sum(np.abs(((lc["time"][keep] - t0 + 0.5 * period) % period) - 0.5 * period) < 0.5 * duration)
    for snr in (15, 25, 40):
        depth = snr * sigma / np.sqrt(max(n_transits, 1))     # total S/N of the folded transit
        model = injected_model(period, duration, depth)
        template = template_from_duration(period, duration, depth)
        for shape in ("flat", "step"):
            t_jump = 0.5 * (lc["time"].min() + lc["time"].max())

            def ttv(tc):
                return np.where(tc > t_jump, STEP, 0.0) if shape == "step" else 0.0 * tc

            def inject(t):
                n = np.round((t - t0) / period)
                tc = t0 + n * period
                tc = tc + ttv(tc)
                # nearest shifted transit (the shift is < P/2)
                return model(t - tc) * model(t - (tc + period + ttv(tc + period))) * model(t - (tc - period + ttv(tc - period)))

            groups, summary = run_grouped(f"inj{star.kepid}", int(star.kepid), period, t0, template.duration,
                                          template, drop=drop, inject=inject, quiet=True)
            rec = {"kepid": int(star.kepid), "koi": star.kepoi_name, "period": period, "duration_h": duration * 24,
                   "snr": snr, "depth_ppm": depth * 1e6, "shape": shape, "k": summary["k"],
                   "category": summary["category"], "n_ok": summary.get("n_ok", 0),
                   "n_groups": summary.get("n_groups", 0)}
            if summary["k"] is not None:
                ok = groups[groups.flag == "ok"]
                # absolute group times against the injected ones (epochs are numbered from t0)
                truth, mixed = [], []
                for g in ok.itertuples():
                    # members are the epochs with data in [first, last]; their mean is g.epoch
                    shifts = ttv(t0 + period * np.array([g.epoch_first, g.epoch_last]))
                    truth.append(t0 + period * g.epoch + shifts[1])
                    mixed.append(np.ptp(shifts) > 0)            # the group straddles the step
                clean = ~np.array(mixed, dtype=bool)
                err = (ok.tc.values - np.array(truth))[clean]
                pull = err / ok.offset_err.values[clean]
                after = np.array([g.epoch_first * period + t0 > t_jump for g in ok.itertuples()])[clean]
                rec.update(n_compared=int(clean.sum()),
                           n_wrong=int(np.sum(np.abs(err) > 2 * duration)),
                           pull_std=float(np.std(pull)) if clean.sum() > 2 else np.nan,
                           pull_max=float(np.abs(pull).max()) if clean.sum() else np.nan,
                           step_found=bool(shape == "step" and after.sum() >= 2 and (~after).sum() >= 2
                                           and not np.any(np.abs(err) > 2 * duration)),
                           halfrange_h=summary.get("oc_halfrange_h", np.nan))
            rows.append(rec)
            print(json.dumps(rec, default=float), flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("name")
    parser.add_argument("--stars", type=int, default=20)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    out = ROOT / "results" / args.name
    d = pd.read_json(out / "summary.jsonl", lines=True).drop_duplicates("kepoi_name", keep="last")
    faint = d[(d.group == "sample") & (d.category == "insufficient")]
    eph = pd.read_csv(ROOT / "samples" / "cumulative_ephemerides.csv")
    eph = eph[[eligible(r) is None for r in eph.itertuples()]]
    rng = np.random.default_rng(42)
    stars = faint.drop_duplicates("kepid").sample(min(args.stars, faint.kepid.nunique()), random_state=1)

    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        futures = []
        for star in stars.itertuples():
            period = float(rng.uniform(9.0, 31.0))
            t0 = float(rng.uniform(130.0, 130.0 + period))
            futures.append(pool.submit(star_records, int(star.kepid), star.kepoi_name,
                                       eph[eph.kepid == star.kepid], period, t0))
        for fut in as_completed(futures):
            rows += fut.result()
    pd.DataFrame(rows).to_csv(out / "injection_grouped.csv", index=False, float_format="%.4g")


if __name__ == "__main__":
    main()
