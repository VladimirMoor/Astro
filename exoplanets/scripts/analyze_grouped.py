"""Overview of group timing of a sample, and of the injection-recovery test.

    .venv/bin/python scripts/analyze_grouped.py fp_nt_only

Reads results/<name>/grouped/summary.jsonl and results/<name>/injection_grouped.csv,
writes results/<name>/grouped/candidates.csv (everything timed and not 'linear').
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def main(name):
    root = ROOT / "results" / name
    d = pd.read_json(root / "grouped" / "summary.jsonl", lines=True).drop_duplicates("kepoi_name", keep="last")
    sample = pd.read_csv(ROOT / "samples" / f"{name}.csv")[["kepoi_name", "koi_model_snr", "koi_kepmag"]]
    d = d.merge(sample, on="kepoi_name", how="left")
    print(f"{len(d)} KOIs: {d.status.str.split(':').str[0].value_counts().to_dict()}")
    done = d[d.status == "done"]
    for grp, part in done.groupby("group"):
        print(f"{grp}: categories {part.category.value_counts().to_dict()}, group size k {part.k.value_counts().sort_index().to_dict()}")
    timed = done[done.category != "insufficient"]
    print("catalogue S/N of timed vs not:",
          f"{timed.koi_model_snr.median():.1f} vs {done[done.category == 'insufficient'].koi_model_snr.median():.1f}")

    cols = ["kepoi_name", "kepid", "group", "category", "k", "n_groups", "n_ok", "n_single", "n_second_event",
            "n_gap_alias", "n_displaced", "period", "duration_h", "oc_halfrange_h", "oc_halfrange_dur", "chi2_robust",
            "median_err_min", "depth_median_ppm", "koi_model_snr"]
    cand = timed[timed.category != "linear"].sort_values("oc_halfrange_dur", ascending=False)
    cand.reindex(columns=cols).to_csv(root / "grouped" / "candidates.csv", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(timed.reindex(columns=cols).sort_values("oc_halfrange_dur", ascending=False)
              .to_string(index=False, float_format=lambda x: f"{x:.3g}"))

    inj_path = root / "injection_grouped.csv"
    if inj_path.exists():
        inj = pd.read_csv(inj_path)
        inj["timed"] = inj.k.notna()
        inj["false_large"] = inj.timed & (inj.shape == "flat") & inj.category.isin(["large", "extreme"])
        summary = inj.groupby(["snr", "shape"]).agg(
            n=("timed", "size"), timed=("timed", "sum"), step_found=("step_found", lambda x: int(np.nansum(x.astype(float)))),
            n_wrong=("n_wrong", "sum"), false_large=("false_large", "sum"), pull_std=("pull_std", "median"),
            k_median=("k", "median"))
        print("\ninjection-recovery in real light curves (per S/N of all transits together):")
        print(summary.to_string())


if __name__ == "__main__":
    main(sys.argv[1])
