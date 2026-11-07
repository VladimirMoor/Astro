"""Grid of single dips in the PDC light curve (+-2 d, 1-d flattened, 3-point bins in red).

    .venv/bin/python scripts/plot_singles.py <pixel_test.csv> <out.png> [--verdict uniform] [--exclude KIC ...]
"""
import argparse
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from ttv.lightcurve import flatten  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv"); ap.add_argument("out")
    ap.add_argument("--verdict", default="uniform")
    ap.add_argument("--exclude", nargs="*", type=int, default=[])
    a = ap.parse_args()
    r = pd.read_csv(a.csv)
    r = r[(r.verdict == a.verdict) & ~r.kic.isin(a.exclude)].sort_values("snr", ascending=False)
    n = len(r); nc = 5; nr = int(np.ceil(n / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(4 * nc, 2.6 * nr), squeeze=False)
    for ax, (_, x) in zip(axes.ravel(), r.iterrows()):
        z = np.load(ROOT / "data" / "lc" / f"kic{int(x.kic)}_long.npz")
        t, f = z["time"], z["flux"]
        m = np.abs(t - x.tc) < 6
        t, f = t[m], f[m] / np.nanmedian(f[m])
        r1 = flatten(t, f, window_days=1.0) - 1
        w = np.abs(t - x.tc) < 2
        ax.plot(t[w] - x.tc, r1[w] * 1e6, ".", ms=2, color="gray")
        k = len(t[w]) // 3 * 3
        ax.plot(t[w][:k].reshape(-1, 3).mean(1) - x.tc, r1[w][:k].reshape(-1, 3).mean(1) * 1e6, "r-", lw=0.8)
        ax.axvspan(-x.duration_h / 48, x.duration_h / 48, color="y", alpha=0.2)
        lim = max(3 * x.depth_pdc_ppm, 600)
        ax.set_ylim(-lim, lim / 2)
        ax.set_title(f"KIC {int(x.kic)} {x.tc:.2f}  S/N {x.snr:.0f}  {x.duration_h:.0f} h", fontsize=8)
        ax.tick_params(labelsize=6)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    fig.tight_layout(); fig.savefig(a.out, dpi=70)
    print(n, "panels ->", a.out)


if __name__ == "__main__":
    main()
