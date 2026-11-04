"""Independent check of a TESS season offset: fold the transits of each season on the Kepler
ephemeris and scan the offset of the Kepler-shaped transit (per-transit linear baseline from
data more than 6 h outside the transit, no ttv.grouped code). Prints the best offset per
season with its Delta chi^2 = 1 range and Delta chi^2 of zero offset; plots the folds.

    .venv/bin/python scripts/tess_fold_check.py results/tess_followup/K00200.01
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from tess_sample import load_sectors, rebin
from ttv.lightcurve import spike_mask
from ttv.model import TransitTemplate
d = Path(sys.argv[1]); koi = d.name; out = d
s = json.loads((d / "summary.json").read_text()); P, t0, tp = s["period"], s["t0_bkjd"], s["template"]
dur = tp["duration_hours"] / 24
secs = load_sectors(s["kic"])
seasons = {}
for x in secs:
    key = int(x[3][0] // 300)                          # sectors within ~300 d fold together
    seasons.setdefault(key, []).append(x)
offs = np.arange(-6, 6, 0.02) / 24
fig, axes = plt.subplots(2, len(seasons), figsize=(4 * len(seasons), 6), squeeze=False)
for col, (key, group) in enumerate(sorted(seasons.items())):
    tt, ff = [], []
    for name, author, e, t, f in group:
        t, f = rebin(t, f, e, 600)
        m = ~spike_mask(f, tp["depth_ppm"] * 1e-6)
        tt.append(t[m]); ff.append(f[m])
    t, f = np.concatenate(tt), np.concatenate(ff)
    n = np.round((t - t0) / P); ph = t - t0 - n * P
    near = np.abs(ph) < 3 * dur + 6 / 24
    t, f, n, ph = t[near], f[near], n[near], ph[near]
    # per-transit linear baseline from out-of-transit (|ph| > 1.2 dur, allowing +-3 h shifts)
    keep = np.zeros(len(t), bool); g = np.ones(len(t))
    for k in np.unique(n):
        m = n == k; oot = m & (np.abs(ph) > dur / 2 + 6 / 24)
        if oot.sum() < 10 or (m & (np.abs(ph) < dur / 2)).sum() < 5: continue
        c = np.polyfit(ph[oot], f[oot], 1); g[m] = np.polyval(c, ph[m]); keep |= m
    ph, y = ph[keep], f[keep] / g[keep]
    tm = TransitTemplate(P, tp["rp"], tp["a"], tp["b"], exp_time=600 / 86400)
    sig = 1.4826 * np.median(np.abs(y - np.median(y)))
    chi = []
    for o in offs:
        sh = tm(ph - o) - 1; A = np.sum(sh * (y - 1)) / np.sum(sh * sh); chi.append(np.sum((y - 1 - A * sh) ** 2) / sig**2)
    chi = np.array(chi); b = offs[chi.argmin()]
    lo = offs[chi - chi.min() <= 1]
    print(f"{koi} sectors {','.join(x[0] for x in group)}: {len(np.unique(n[keep]))} transits, best offset {b*24:+.2f} h "
          f"(1-sigma {lo.min()*24:+.2f}..{lo.max()*24:+.2f}), dchi2(0 vs best) {np.interp(0, offs, chi) - chi.min():.1f}")
    ax = axes[0, col]; bins = np.arange(-3 * dur, 3 * dur, 0.4 / 24); idx = np.digitize(ph, bins)
    bm = [np.mean(y[idx == i]) if np.sum(idx == i) > 3 else np.nan for i in range(1, len(bins))]
    ax.plot(ph * 24, (y - 1) * 1e6, ".", ms=1, alpha=.3, color="gray"); ax.plot((bins[:-1] + 0.2 / 24) * 24, (np.array(bm) - 1) * 1e6, "ko", ms=3)
    x = np.linspace(-3 * dur, 3 * dur, 500)
    ax.plot(x * 24, (tm(x) - 1) * 1e6, "b-", label="Kepler ephemeris"); ax.plot(x * 24, (tm(x - b) - 1) * 1e6, "r-", label=f"{b*24:+.2f} h")
    ax.set_ylim(-2.2 * tp["depth_ppm"], 1.2 * tp["depth_ppm"]); ax.set_title(",".join(x[0] for x in group)); ax.legend(fontsize=7)
    axes[1, col].plot(offs * 24, chi - chi.min()); axes[1, col].set_ylim(0, 60); axes[1, col].set_xlabel("offset [h]")
fig.tight_layout(); fig.savefig(out / f"{koi}_fold.png", dpi=80)
