"""Рисунок к восемнадцатой части REPORT.md: кривые блеска 12 звёзд за облаками с самой сильной надёжной
переменностью (избыток дисперсии G по 60-суточным окнам > 20 шумов). Полосы приведены к G по закону пыли:
ΔG, ΔBP/1,33, ΔRP/0,75 — при изменении колонки пыли три кривые совпадают."""
import json
import pathlib
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_dust_events import lightcurve  # noqa: E402

cat = json.load(open(S.OUT / "dust_events.json"))["catalogue"]
c = sorted([x for x in cat if x["role"] == "behind" and x["var_snr"] > 20], key=lambda x: -x["var_g"])[:12]
fig, axs = plt.subplots(3, 4, figsize=(15, 9), sharex=True)
eps = {}
for ax, x in zip(axs.flat, c):
    if x["cloud"] not in eps:
        eps[x["cloud"]] = np.load(S.CACHE / f"{x['cloud']}_epoch.npz")
    L = lightcurve(eps[x["cloud"]], x["source_id"])
    t = 2010.0 + L[:, 0] / 365.25
    for col, k, sc, lab in ((1, "k", 1.0, "ΔG"), (2, "#1f77b4", 1.33, "ΔBP / 1,33"), (3, "#d62728", 0.75, "ΔRP / 0,75")):
        y = 1e3 * (L[:, col] - np.median(L[:, col])) / sc
        ax.plot(t, y, "-o", color=k, ms=3, lw=1, label=lab)
    ax.invert_yaxis()
    ax.set_title(f"{x['cloud']} {x['source_id']}\nG {x['G']:.1f}, E {x['E']:.2f}; BP/G {x['slope_BP_G']:.2f}, RP/G {x['slope_RP_G']:.2f}".replace(".", ","), fontsize=8)
    ax.tick_params(labelsize=7)
axs[0, 0].legend(fontsize=7, frameon=False)
for ax in axs[:, 0]:
    ax.set_ylabel("ммаг (вниз — тусклее)", fontsize=8)
for ax in axs[-1]:
    ax.set_xlabel("год", fontsize=8)
fig.suptitle("Звёзды за облаками с самой сильной переменностью: полосы приведены к G по закону пыли (совпадают при пыли)", fontsize=10)
fig.tight_layout()
fig.savefig(S.OUT / "dust_events.png", dpi=120)
print("ok")
