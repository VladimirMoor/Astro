"""Close-up of every epoch of the candidate chains (scripts/vet_chains.py), for checking by eye.

    .venv/bin/python scripts/chain_zoom.py eb_detached [KIC...]

For each candidate star writes results/single_events/<name>/<star>/chain_zoom.png: one panel per
epoch of the chain with data around it, +-max(1 d, 4 durations) around the member time (or the linear
prediction for an epoch without a member); masked eclipse cadences in grey.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.eclipses import eclipse_mask_from_data, villanova_ephemeris  # noqa: E402
from ttv.lightcurve import load_kepler  # noqa: E402


def zoom(root, c):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lc = load_kepler(int(c.kic))
    t, f = lc["time"], lc["flux"]
    m = (eclipse_mask_from_data(t, f, villanova_ephemeris(int(c.kic))) if np.isfinite(c.p_eb)
         else np.zeros(len(t), dtype=bool))
    tc = np.array([float(x) for x in str(c.tc).split()])
    n = np.round((tc - tc[0]) / c.period).astype(int)
    p, t0 = np.polyfit(n, tc, 1) if len(tc) > 1 else (c.period, tc[0])
    hw = max(1.0, 4 * c.duration_h / 24)
    epochs = [e for e in range(int(np.floor((t.min() - t0) / p)), int(np.ceil((t.max() - t0) / p)) + 1)
              if e in n or np.any(np.abs(t - (t0 + e * p)) < hw)]          # epochs with data around them
    cols = min(len(epochs), 8)
    rows = int(np.ceil(len(epochs) / cols))
    fig, axs = plt.subplots(rows, cols, figsize=(2.6 * cols, 2.3 * rows), squeeze=False)
    for ax in axs.ravel():
        ax.axis("off")
    for ax, e in zip(axs.ravel(), epochs):
        member = e in n
        x = tc[list(n).index(e)] if member else t0 + e * p
        w = np.abs(t - x) < hw
        ax.axis("on")
        ax.plot(t[w & ~m] - x, f[w & ~m], ".", ms=1.5, color="k")
        ax.plot(t[w & m] - x, f[w & m], ".", ms=1.5, color="0.75")
        ax.axvspan(-0.5 * c.duration_h / 24, 0.5 * c.duration_h / 24, color="red" if member else "blue", alpha=0.12)
        ax.set_title(f"E{e} {x:.2f}" + (" *" if member else ""), fontsize=7)
        ax.tick_params(labelsize=6)
    fig.suptitle(f"{c['name']}: P = {c.period:.2f} d, {int(c.n_events)} events, depth {c.depth_ppm:.0f} ppm, "
                 f"{c.duration_h:.1f} h (red: member, blue: expected)", fontsize=9)
    fig.tight_layout()
    fig.savefig(root / c["name"] / "chain_zoom.png", dpi=80)
    plt.close(fig)


def main():
    name = sys.argv[1]
    root = ROOT / "results" / "single_events" / name
    cand = pd.read_csv(root / "candidates.csv")
    if len(sys.argv) > 2:
        cand = cand[cand["name"].isin(sys.argv[2:])]
    for _, c in cand.iterrows():
        zoom(root, c)
        print(c["name"], flush=True)


if __name__ == "__main__":
    main()
