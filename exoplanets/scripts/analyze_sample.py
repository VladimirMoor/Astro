"""Overview of a processed sample: category counts, O-C size vs period, candidate list.

    .venv/bin/python scripts/analyze_sample.py fp_nt_only

Writes results/<name>/overview.png and results/<name>/candidates.csv
(everything not 'linear' or 'insufficient', largest O-C first).
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

COLORS = {"linear": "#9aa5b1", "ttv": "#2a6fdb", "large": "#e8a33d", "extreme": "#d1495b",
          "half_period_mix": "#7b4fd6", "insufficient": "#d9dde2", "sporadic": "#c7cdd4"}


def main(name):
    out = ROOT / "results" / name
    d = pd.read_csv(out / "summary.csv").drop_duplicates("kepoi_name", keep="last")    # reruns append
    done = d[d.status == "done"]
    print(f"{len(d)} KOIs: {d.status.str.split(':').str[0].value_counts().to_dict()}")
    print("categories:", done.category.value_counts().to_dict())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    for cat, grp in done[done.n_ok >= 8].groupby("category"):
        ax1.scatter(grp.period, grp.oc_halfrange_h, s=18, color=COLORS.get(cat, "k"), label=f"{cat} ({len(grp)})")
        ax2.scatter(grp.period, grp.oc_halfrange_dur, s=18, color=COLORS.get(cat, "k"))
    ctrl = done[(done.group == "control") & (done.n_ok >= 8)]
    for ax, col in ((ax1, "oc_halfrange_h"), (ax2, "oc_halfrange_dur")):
        ax.scatter(ctrl.period, ctrl[col], s=80, facecolors="none", edgecolors="k", label="control" if ax is ax1 else None)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Period [d]")
    p = np.logspace(np.log10(4), np.log10(70), 50)
    ax1.plot(p, 24 * 0.03 * p, ":", color="0.4", label="~3% of P (Jupiter near resonance)")
    ax1.axhline(24, color="#d1495b", lw=0.8, ls="--", label="1 day")
    ax1.set_ylabel("O-C half-range (5-95%) [hours]")
    ax2.axhline(1, color="#e8a33d", lw=0.8, ls="--", label="one transit duration")
    ax2.set_ylabel("O-C half-range / transit duration")
    ax1.legend(fontsize=8, loc="upper left"); ax2.legend(fontsize=8, loc="upper left")
    ax1.set_title(f"{name}: {len(done)} KOIs timed, {int((done.n_ok >= 8).sum())} with >= 8 transits")
    fig.tight_layout()
    fig.savefig(out / "overview.png", dpi=140)

    cols = ["kepoi_name", "kepid", "group", "category", "period", "duration_h", "n_ok", "n_weak", "n_step",
            "n_shared", "oc_halfrange_h", "oc_halfrange_dur", "oc_halfrange_period", "chi2_dof", "max_jump_h",
            "median_err_min", "frac_half_period", "odd_even_depth_sigma", "depth_median_ppm", "depth_scatter"]
    cand = done[~done.category.isin(["linear", "insufficient", "sporadic"])].sort_values("oc_halfrange_h", ascending=False)
    cand[cols].to_csv(out / "candidates.csv", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(cand[cols].head(40).to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main(sys.argv[1])
