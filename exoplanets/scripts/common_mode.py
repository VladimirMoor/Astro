"""Times when many stars of a stage-3 run show an event at once: spacecraft systematics.

    .venv/bin/python scripts/common_mode.py eb_detached [--bin 0.5] [--fap 0.01]

Each star contributes at most one count per time bin (events flagged ok, step or outlier). A bin
is vetoed when its count exceeds the Poisson level of the median bin at a total false-alarm
probability `fap` over all bins. In the 788 detached binaries 48 half-day bins (24 d, 1.6% of the
mission) hold 13% of all events, e.g. BKJD 1093.5-1094.5, where 99 stars have a dip. Writes
results/single_events/<name>/common_mode.csv (start, end, n_stars), which
scripts/single_events.py --veto uses to flag events as "common" and keep them out of chains.
"""

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson

ROOT = Path(__file__).resolve().parent.parent


def common_mode(name, width=0.5, fap=0.01):
    root = ROOT / "results" / "single_events" / name
    counts = {}
    for path in root.glob("*/events.csv"):
        if os.path.getsize(path) < 5:
            continue
        e = pd.read_csv(path)
        e = e[e.flag.isin(["ok", "step", "outlier"])]
        t = np.where(np.isfinite(e.tc), e.tc, e.t0_coarse)
        for b in np.unique(np.floor(t / width).astype(int)):
            counts[b] = counts.get(b, 0) + 1
    lo, hi = min(counts), max(counts)
    h = np.array([counts.get(b, 0) for b in range(lo, hi + 1)])
    threshold = poisson.isf(fap / len(h), np.median(h) + 0.5)
    bad = [(lo + i) for i in np.where(h > threshold)[0]]
    out = pd.DataFrame({"start": [b * width for b in bad], "end": [(b + 1) * width for b in bad],
                        "n_stars": [counts[b] for b in bad]})
    out.to_csv(root / "common_mode.csv", index=False)
    print(f"{len(bad)} vetoed bins of {width} d (threshold {threshold:.0f} stars, median {np.median(h):.0f}); "
          f"{out.n_stars.sum() / h.sum():.1%} of star-bins with events")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--bin", type=float, default=0.5)
    ap.add_argument("--fap", type=float, default=0.01)
    a = ap.parse_args()
    common_mode(a.name, a.bin, a.fap)
