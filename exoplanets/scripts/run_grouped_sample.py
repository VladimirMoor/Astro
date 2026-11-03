"""Group timing of the KOIs of a processed sample that were too faint for per-transit timing.

    .venv/bin/python scripts/run_grouped_sample.py fp_nt_only [--workers 4]

Takes the "insufficient" KOIs from results/<name>/summary.jsonl, plus the
controls, masks the other KOIs of each star at their catalogue ephemerides and
runs scripts/measure_grouped.run_grouped. Light curves must already be cached
(run_sample.py downloads them). Resumable.

Writes results/<name>/grouped/<koi>/ and results/<name>/grouped/summary.jsonl.
"""

import argparse
import json
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from measure_grouped import run_grouped
from run_sample import _events, _sorted_events, eligible, mask_events
from ttv.model import template_from_duration


def sibling_mask(koi, siblings):
    """drop(t) for the other KOIs of the star that could pass for this one's transit.

    A sibling much shallower than the target (< 0.3 of its depth) cannot, and is
    left in. The +-0.25 d TTV allowance of run_sample is capped at 5% of the
    sibling's period: for a 1.6 d sibling it would mask ~40% of the light
    curve (Kepler-9 d against Kepler-9 b).
    """
    events = []
    for s in siblings:
        if np.isfinite(koi["koi_depth"]) and np.isfinite(s["koi_depth"]) and s["koi_depth"] < 0.3 * koi["koi_depth"]:
            continue
        times, _ = _events(s["koi_period"], s["koi_time0bk"], s["koi_duration"] / 24)
        halves = np.full(times.shape, 0.75 * s["koi_duration"] / 24 + min(0.25, 0.05 * s["koi_period"]))
        events.append(_sorted_events(times, halves))
    return mask_events(events) if events else None


def one(koi, siblings, out_dir):
    """Runs in a worker process. koi: dict of catalogue columns; siblings: list of the same."""
    period, duration = koi["koi_period"], koi["koi_duration"] / 24
    depth = koi["koi_depth"] * 1e-6 if np.isfinite(koi["koi_depth"]) else None
    template = template_from_duration(period, duration, depth)
    drop = sibling_mask(koi, siblings)
    try:
        _, summary = run_grouped(koi["kepoi_name"], int(koi["kepid"]), period, koi["koi_time0bk"], template.duration,
                                 template, out_dir / koi["kepoi_name"], drop=drop, quiet=True)
        summary.pop("tried", None)
        return dict(status="done", **summary)
    except Exception as exc:
        (out_dir / "errors.log").open("a").write(f"{koi['kepoi_name']}\n{traceback.format_exc()}\n")
        return {"status": f"error: {type(exc).__name__}: {exc}"[:200]}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("name")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    root = ROOT / "results" / args.name
    d = pd.read_json(root / "summary.jsonl", lines=True).drop_duplicates("kepoi_name", keep="last")
    todo_names = d.kepoi_name[(d.group == "control") | (d.category == "insufficient")]
    sample = pd.concat([pd.read_csv(ROOT / "samples" / f"{args.name}.csv"), pd.read_csv(ROOT / "samples" / "controls.csv")])
    sample = sample.drop_duplicates("kepoi_name").set_index("kepoi_name")
    eph = pd.read_csv(ROOT / "samples" / "cumulative_ephemerides.csv")
    depth_of = eph.set_index("kepoi_name").koi_depth
    eph = eph[[eligible(r) is None for r in eph.itertuples()]]       # as in run_sample: no long "transits"
    group_of = d.set_index("kepoi_name").group

    out = root / "grouped"
    out.mkdir(parents=True, exist_ok=True)
    summary_path = out / "summary.jsonl"
    done = set()
    if summary_path.exists():
        prev = pd.read_json(summary_path, lines=True)
        done = set(prev.kepoi_name[prev.status == "done"])
    todo = [n for n in todo_names if n not in done]
    print(f"{len(todo_names)} KOIs, {len(done)} done, {len(todo)} to go")

    with ProcessPoolExecutor(args.workers) as pool:
        futures = {}
        for name in todo:
            row = sample.loc[name]
            koi = {"kepoi_name": name, **{c: row[c] for c in ("kepid", "koi_period", "koi_time0bk", "koi_duration", "koi_depth")}}
            if not np.isfinite(koi["koi_depth"]):                    # some sample rows lack it
                koi["koi_depth"] = float(depth_of.get(name, np.nan))
            siblings = eph[(eph.kepid == row.kepid) & (eph.kepoi_name != name)][
                ["koi_period", "koi_time0bk", "koi_duration", "koi_depth"]].to_dict(orient="records")
            futures[pool.submit(one, koi, siblings, out)] = koi
        for i, fut in enumerate(as_completed(futures), 1):
            koi = futures[fut]
            record = {"kepoi_name": koi["kepoi_name"], "kepid": int(koi["kepid"]), "group": group_of[koi["kepoi_name"]],
                      "koi_period": koi["koi_period"], "koi_duration_h": koi["koi_duration"],
                      "koi_depth_ppm": koi["koi_depth"], **fut.result()}
            record.pop("name", None)
            with summary_path.open("a") as fh:
                fh.write(json.dumps(record, default=float) + "\n")
            print(f"[{i}/{len(todo)}] {koi['kepoi_name']}: k={record.get('k')} {record.get('category', record['status'])}",
                  flush=True)


if __name__ == "__main__":
    main()
