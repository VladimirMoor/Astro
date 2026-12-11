"""Corner plot of the Kepler-603 MCMC v2 posterior (second half of the chain, thinned).

Masses are scaled from the model's M* = 1.1 Msun to M* = 1.24 Msun (TTVs constrain m/M*).
Usage: python scripts/kepler603_corner.py
"""
from pathlib import Path

import corner
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/kepler603"
M_SCALE = 1.24 / 1.1
M_EARTH_PER_JUP = 317.83

d = np.load(OUT / "mcmc_chain_v2.npz", allow_pickle=True)
names = [str(n) for n in d["names"]]
ch = d["chain"]
ch = ch[ch.shape[0] // 2::300].reshape(-1, ch.shape[2])
i = {n: k for k, n in enumerate(names)}

e = lambda a, b: ch[:, i[a]] ** 2 + ch[:, i[b]] ** 2
cols = [
    (ch[:, i["P_X"]], r"$P_X$ (d)"),
    (ch[:, i["m_X"]] * M_SCALE / M_EARTH_PER_JUP, r"$m_X$ ($M_\mathrm{J}$)"),
    (e("secw_X", "sesw_X"), r"$e_X$"),
    (ch[:, i["m_b"]] * M_SCALE, r"$m_b$ ($M_\oplus$)"),
    (ch[:, i["m_c"]] * M_SCALE, r"$m_c$ ($M_\oplus$)"),
    (e("secw_b", "sesw_b"), r"$e_b$"),
    (np.degrees(np.arctan2(ch[:, i["sesw_b"]], ch[:, i["secw_b"]])), r"$\omega_b$ (deg)"),
    (e("secw_c", "sesw_c"), r"$e_c$"),
]
X = np.column_stack([c for c, _ in cols])
labels = [l for _, l in cols]
print(f"{len(X)} samples")
for (c, l) in cols:
    q = np.percentile(c, [16, 50, 84])
    print(f"{l:28s} {q[1]:.4g} (+{q[2]-q[1]:.3g} / -{q[1]-q[0]:.3g})")

fig = corner.corner(X, labels=labels, quantiles=[0.16, 0.5, 0.84], show_titles=True, title_fmt=".3g",
                    title_kwargs={"fontsize": 9}, label_kwargs={"fontsize": 10}, color="#1f5fa8",
                    plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865), smooth=1.0, bins=30)
fig.suptitle("Kepler-603 MCMC v2 posterior (masses for $M_* = 1.24\\,M_\\odot$; chain not formally converged)",
             fontsize=11, y=1.01)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"paper/fig5_corner.{ext}", dpi=150, bbox_inches="tight")
print("wrote paper/fig5_corner.pdf/png")
