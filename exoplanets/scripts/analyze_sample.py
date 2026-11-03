"""Overview of a processed sample: category counts, O-C size vs period, candidate list.

    .venv/bin/python scripts/analyze_sample.py fp_nt_only [--recompute]

--recompute rebuilds the metrics from the saved per-KOI transit tables (after a
change in ttv/anomaly.py) without re-timing the light curves.

Writes results/<name>/overview.png and results/<name>/candidates.csv
(everything not 'linear', 'insufficient' or 'sporadic', plus 'linear' ones with a
displaced transit; largest O-C first).
"""

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.anomaly import oc_metrics

OC_COLUMNS = ["oc_halfrange_h", "oc_halfrange_dur", "oc_halfrange_period", "oc_rms_h", "median_err_min",
              "chi2_dof", "chi2_robust", "n_outliers", "max_jump_h", "frac_half_period",
              "odd_even_depth_sigma", "depth_median_ppm", "depth_scatter"]

COLORS = {"linear": "#9aa5b1", "ttv": "#2a6fdb", "large": "#e8a33d", "extreme": "#d1495b",
          "half_period_mix": "#7b4fd6", "insufficient": "#d9dde2", "sporadic": "#c7cdd4"}


def recompute_metrics(out, d):
    """Metrics from the saved per-KOI transit tables, without re-timing the light curves."""
    for i, row in d[d.status == "done"].iterrows():
        koi_dir = out / row.kepoi_name
        times = pd.read_csv(koi_dir / "transit_times.csv")
        summary = json.loads((koi_dir / "summary.json").read_text())
        metrics = oc_metrics(times, summary["period"], summary["template"]["duration_hours"] / 24)
        (koi_dir / "metrics.json").write_text(json.dumps(metrics, indent=2))
        for k in d.columns.intersection(OC_COLUMNS):
            d.at[i, k] = np.nan
        for k, v in metrics.items():
            d.at[i, k] = v
    with (out / "summary.jsonl").open("w") as fh:
        for rec in d.to_dict(orient="records"):
            fh.write(json.dumps(rec, default=float) + "\n")
    return d


def main(name, recompute=False):
    out = ROOT / "results" / name
    d = pd.read_json(out / "summary.jsonl", lines=True).drop_duplicates("kepoi_name", keep="last")    # reruns append
    if recompute:
        d = recompute_metrics(out, d.reset_index(drop=True))
    done = d[d.status == "done"]
    print(f"{len(d)} KOIs: {d.status.str.split(':').str[0].value_counts().to_dict()}")
    print("categories:", done.category.value_counts().to_dict())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.8))
    timed = done[~done.category.isin(["insufficient", "sporadic"])]     # O-C of these is meaningless
    for cat, grp in timed.groupby("category"):
        ax1.scatter(grp.period, grp.oc_halfrange_h, s=18, color=COLORS.get(cat, "k"), label=f"{cat} ({len(grp)})")
        ax2.scatter(grp.period, grp.oc_halfrange_dur, s=18, color=COLORS.get(cat, "k"))
    ctrl = timed[timed.group == "control"]
    for ax, col in ((ax1, "oc_halfrange_h"), (ax2, "oc_halfrange_dur")):
        ax.scatter(ctrl.period, ctrl[col], s=80, facecolors="none", edgecolors="k", label="control" if ax is ax1 else None)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Period [d]")
    p = np.logspace(np.log10(4), np.log10(70), 50)
    ax1.plot(p, 24 * 0.03 * p, ":", color="0.4", label="~3% of P (Jupiter near resonance)")
    ax1.axhline(24, color="#d1495b", lw=0.8, ls="--", label="1 day")
    ax1.set_ylabel("O-C half-range (5-95%) [hours]")
    ax2.axhline(1, color="#e8a33d", lw=0.8, ls="--", label="one transit duration")
    ax2.set_ylabel("O-C half-range / transit duration")
    handles = ax1.get_legend_handles_labels()[0] + ax2.get_legend_handles_labels()[0]
    fig.legend(handles=handles, fontsize=8, loc="lower center", ncol=5, frameon=False)
    fig.subplots_adjust(bottom=0.24)
    ax1.set_title(f"{name}: {len(done)} KOIs processed, {len(timed)} with a usable O-C")
    fig.savefig(out / "overview.png", dpi=140)

    cols = ["kepoi_name", "kepid", "group", "category", "period", "duration_h", "n_ok", "n_weak", "n_step",
            "n_shared", "n_gap_alias", "n_second_event", "n_displaced", "n_outliers", "oc_halfrange_h", "oc_halfrange_dur", "oc_halfrange_period", "chi2_dof", "chi2_robust", "max_jump_h",
            "median_err_min", "frac_half_period", "odd_even_depth_sigma", "depth_median_ppm", "depth_scatter"]
    # a single transit moved with no dip left at its expected place is what the project looks for,
    # even when the rest of the O-C is flat
    cand = done[~done.category.isin(["linear", "insufficient", "sporadic"])
                | ((done.category == "linear") & (done.n_displaced > 0))].sort_values("oc_halfrange_h", ascending=False)
    cand[cols].to_csv(out / "candidates.csv", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(cand[cols].head(40).to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main(sys.argv[1], recompute="--recompute" in sys.argv)
