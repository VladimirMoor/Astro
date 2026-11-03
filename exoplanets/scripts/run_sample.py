"""Run the timing pipeline on a sample of KOIs and collect anomaly metrics.

    .venv/bin/python scripts/run_sample.py samples/fp_nt_only.csv --name fp_nt_only

The sample CSV needs the cumulative-table columns kepoi_name, kepid, koi_period,
koi_time0bk, koi_duration [h], koi_depth [ppm]. Every star (download and timing
of its KOIs) is one job for a pool of worker processes.
Finished KOIs are skipped on rerun, so an interrupted run just continues.

Writes results/<name>/<koi>/ (per-KOI outputs) and results/<name>/summary.jsonl.
"""

import argparse
import json
import sys
import time as clock
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from measure_oc import run_target
from ttv.anomaly import oc_metrics
from ttv.lightcurve import load_kepler
from ttv.model import template_from_duration

def work(kic, rows, ephemerides, out_root):
    """Download (or read from the cache) one star's light curve and time its sample KOIs.

    Runs in a worker process: the download code swaps sys.stdout, which breaks
    printing when done in threads. Returns {koi: record fields}, error or None.
    """
    records, error = {}, None
    skip = {r.kepoi_name: eligible(r) for r in rows.itertuples()}
    try:
        load_kepler(kic)
        for row, times, summary in process_star(kic, rows[[skip[n] is None for n in rows.kepoi_name]],
                                                ephemerides, out_root):
            metrics = oc_metrics(times, summary["period"], summary["template"]["duration_hours"] / 24)
            (out_root / row.kepoi_name / "metrics.json").write_text(json.dumps(metrics, indent=2))
            records[row.kepoi_name] = dict(status="done", period=summary["period"],
                                           duration_h=summary["template"]["duration_hours"], **metrics)
    except Exception as exc:                           # keep going; the error is in the table
        error = f"error: {type(exc).__name__}: {exc}"[:200]
        (out_root / "errors.log").open("a").write(f"KIC {kic}\n{traceback.format_exc()}\n")
    return records, error


def eligible(row):
    """Reason to skip a KOI, or None."""
    if not np.isfinite(row.koi_duration) or row.koi_duration <= 0:
        return "no duration"
    if row.koi_duration > 24 or row.koi_duration / 24 > 0.2 * row.koi_period:
        return "duration too long for a transit"
    if row.koi_duration < 0.5:
        return "duration shorter than the 0.5 h cadence"
    return None


def _events(period, t0, duration, span=(120.0, 1600.0)):
    """Predicted transit times of one KOI with mask half-widths, padded for moderate TTVs.

    The pad is 0.25 d, but at most 5% of the period: for a 1.6 d sibling a fixed
    0.25 d would mask ~40% of the light curve (Kepler-9 d against Kepler-9 b).
    """
    n = np.arange(np.floor((span[0] - t0) / period), np.ceil((span[1] - t0) / period) + 1)
    return t0 + period * n, np.full(n.shape, 0.75 * duration + min(0.25, 0.05 * period))


def maskable(target_depth, sibling_depth):
    """A sibling much shallower than the target (< 0.3 of its depth, ppm) cannot pass
    for its transit and is not masked; unknown depths are masked."""
    return not (np.isfinite(target_depth) and np.isfinite(sibling_depth) and sibling_depth < 0.3 * target_depth)


def mask_events(events):
    """drop(t) masking every (times, half-widths) pair in events: other KOIs on the same star."""
    def drop(t):
        mask = np.zeros_like(t, dtype=bool)
        for centers, halves in events:
            idx = np.searchsorted(centers, t)
            for j in (np.clip(idx - 1, 0, len(centers) - 1), np.clip(idx, 0, len(centers) - 1)):
                mask |= np.abs(t - centers[j]) <= halves[j]
        return mask
    return drop


def _sorted_events(times, halves):
    order = np.argsort(times)
    return times[order], halves[order]


def _run_one(koi, kic, out, others, shared=None):
    """others: list of (times, half-widths) to mask; shared: events claimed by siblings."""
    period, duration = koi.koi_period, koi.koi_duration / 24
    depth = koi.koi_depth * 1e-6 if np.isfinite(koi.koi_depth) else None
    template = template_from_duration(period, duration, depth)
    drop = mask_events([_sorted_events(*e) for e in others]) if others else None
    return run_target(koi.kepoi_name, int(kic), period, koi.koi_time0bk, template.duration, template,
                      out, title=koi.kepoi_name, drop=drop, shared=shared)


def process_star(kic, rows, ephemerides, out_root):
    """All sample KOIs of one star. Yields (row, metrics, summary).

    With other KOIs on the star, a +-P/2 window happily picks a sibling's transit,
    and siblings can have TTVs larger than any mask pad (Kepler-9 b/c). So:
    round 1 times every KOI on the star with the others masked at their linear
    ephemerides; round 2 retimes the sample KOIs and flags as "shared" every
    transit that a sibling also claimed in round 1. Those are left out of O-C:
    fewer points, but none that belong to another object. Assigning contested
    events properly needs a joint fit of all KOIs on the star (not done).
    """
    others_all = ephemerides[(ephemerides.kepid == kic)].copy()
    others_all = others_all[[eligible(r) is None for r in others_all.itertuples()]]
    depth = others_all.set_index("kepoi_name").koi_depth

    def masks_for(name):
        return [_events(o.koi_period, o.koi_time0bk, o.koi_duration / 24) for o in others_all.itertuples()
                if o.kepoi_name != name and maskable(depth.get(name, np.nan), o.koi_depth)]

    if len(others_all) <= 1:
        for row in rows.itertuples():
            times, summary = _run_one(row, kic, out_root / row.kepoi_name, [])
            yield row, times, summary
        return

    first = {}
    for koi in others_all.itertuples():
        in_sample = rows[rows.kepoi_name == koi.kepoi_name]
        koi_row = in_sample.iloc[0] if len(in_sample) else _as_row(koi)
        times, summary = _run_one(koi_row, kic, out_root / "_round1" / koi.kepoi_name, masks_for(koi.kepoi_name))
        first[koi.kepoi_name] = (times[times.flag == "ok"], summary, koi.koi_duration / 24)

    for row in rows.itertuples():
        own_dur = row.koi_duration / 24
        others = masks_for(row.kepoi_name)
        claimed = [(m.tc.values, np.full(len(m), 0.5 * max(own_dur, dur)))
                   for name, (m, _, dur) in first.items() if name != row.kepoi_name]
        shared = (np.concatenate([c[0] for c in claimed]), np.concatenate([c[1] for c in claimed]))
        times, summary = _run_one(row, kic, out_root / row.kepoi_name, others, shared)
        summary["siblings"] = [n for n in first if n != row.kepoi_name]
        yield row, times, summary


def _as_row(koi):
    """A catalogue sibling that is not in the sample, shaped like a sample row."""
    return pd.Series({"kepoi_name": koi.kepoi_name, "koi_period": koi.koi_period,
                      "koi_time0bk": koi.koi_time0bk, "koi_duration": koi.koi_duration, "koi_depth": np.nan})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sample", help="CSV with KOI rows")
    parser.add_argument("--name", required=True, help="results/<name>/")
    parser.add_argument("--workers", type=int, default=4, help="parallel processes (download and timing)")
    parser.add_argument("--limit", type=int, default=None, help="process only the first N KOIs")
    args = parser.parse_args()

    sample = pd.read_csv(args.sample)
    sample["group"] = "sample"
    controls = pd.read_csv(ROOT / "samples" / "controls.csv")
    controls["group"] = "control"
    sample = pd.concat([controls, sample], ignore_index=True).drop_duplicates("kepoi_name")
    if args.limit:
        sample = sample.head(args.limit)

    ephemerides = pd.read_csv(ROOT / "samples" / "cumulative_ephemerides.csv")
    out_root = ROOT / "results" / args.name
    out_root.mkdir(parents=True, exist_ok=True)
    summary_path = out_root / "summary.jsonl"
    if summary_path.exists():
        previous = pd.read_json(summary_path, lines=True).drop_duplicates("kepoi_name", keep="last")
        done = set(previous.kepoi_name[~previous.status.str.startswith("error")])    # errors are retried
    else:
        done = set()
    todo = sample[~sample.kepoi_name.isin(done)]
    print(f"{len(sample)} KOIs, {len(done)} already done, {len(todo)} to go")

    by_kic = {kic: grp for kic, grp in todo.groupby("kepid")}
    start = clock.time()
    n_done = 0
    with ProcessPoolExecutor(args.workers) as pool:
        futures = {pool.submit(work, int(kic), grp, ephemerides[ephemerides.kepid == kic], out_root): kic
                   for kic, grp in by_kic.items()}
        for fut in as_completed(futures):
            kic = futures[fut]
            rows = by_kic[kic]
            skip = {r.kepoi_name: eligible(r) for r in rows.itertuples()}
            records, error = fut.result()
            for row in rows.itertuples():
                record = {"kepoi_name": row.kepoi_name, "kepid": int(kic), "group": row.group,
                          "koi_period": row.koi_period, "koi_duration_h": row.koi_duration,
                          "koi_depth_ppm": row.koi_depth}
                if skip[row.kepoi_name]:
                    record["status"] = f"skipped: {skip[row.kepoi_name]}"
                else:
                    record.update(records.get(row.kepoi_name, {"status": error or "error: not processed"}))
                with summary_path.open("a") as fh:          # one JSON record per line: columns vary
                    fh.write(json.dumps(record, default=float) + "\n")
                n_done += 1
                rate = (clock.time() - start) / n_done
                print(f"[{n_done}/{len(todo)}] {row.kepoi_name}: {record.get('category', record['status'])}"
                      f"  ({rate:.0f} s/KOI, ~{rate * (len(todo) - n_done) / 60:.0f} min left)", flush=True)


if __name__ == "__main__":
    main()
