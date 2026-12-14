"""Рисунок к разделу «Цвет трендов по стопке» в results/ism_trends/REPORT.md.

Плоскость (ΔRP/ΔG, ΔBP/ΔG) для избыточных трендов звёзд за облаком (разность ковариаций с парами без пыли):
облака с эллипсами 1σ, общее среднее (1σ и 2σ), закон поглощения пыли, изменение температуры звезды,
серое изменение и «цвет» трендов у звёзд без пыли (полые маркеры)."""
import json
import pathlib

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Ellipse  # noqa: E402

# те же цвета и маркеры, что в ism_trends_figure.py (тот скрипт при импорте перерисовывает свой рисунок)
FIELDS = {
    "ophiuchus": ("Змееносец, 140 пк", "#0072B2", "o"),
    "taurus": ("Телец, 140 пк", "#E69F00", "s"),
    "cra": ("Южная Корона, 150 пк", "#009E73", "D"),
    "lupus": ("Волк, 155 пк", "#CC79A7", "^"),
    "chamaeleon": ("Хамелеон, 190 пк", "#D55E00", "v"),
    "perseus": ("Персей, 300 пк", "#56B4E9", "P"),
}

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
d = json.load(open(OUT / "chroma.json"))
comb = d["combined"]


def ellipse(ax, m, C, nsig, **kw):
    w, U = np.linalg.eigh(np.array(C))
    # оси рисунка: x = RP/G, y = BP/G, а в C порядок (BP/G, RP/G)
    ang = np.degrees(np.arctan2(U[0, 1], U[1, 1]))
    ax.add_patch(Ellipse((m[1], m[0]), 2 * nsig * np.sqrt(w[1]), 2 * nsig * np.sqrt(w[0]), angle=ang, **kw))


fig, ax = plt.subplots(figsize=(7.2, 6.2))
for r in d["fields"]:
    if r["name"] not in comb["clouds"]:
        continue
    lab, col, mk = FIELDS[r["name"]]
    m = (r["excess_bp_g"], r["excess_rp_g"])
    ellipse(ax, m, r["boot_cov_bp_rp"], 1, fc=col, ec=col, alpha=0.15, lw=1)
    ax.plot(m[1], m[0], mk, color=col, ms=8, label=lab.split(",")[0])
    ax.plot(r["base_rp_g"], r["base_bp_g"], mk, color=col, ms=7, mfc="white", mew=1.5)
m = (comb["bp_g"], comb["rp_g"])
for k, a in ((2, 0.10), (1, 0.25)):
    ellipse(ax, m, comb["cov"], k, fc="k", ec="k", alpha=a, lw=1.2)
ax.plot(m[1], m[0], "o", color="k", ms=9, label=f"среднее 6 облаков: {m[0]:.2f} ± {np.sqrt(comb['cov'][0][0]):.2f}, "
        f"{m[1]:.2f} ± {np.sqrt(comb['cov'][1][1]):.2f}")
ax.plot(*comb["dust"][::-1], "*", color="#c00000", ms=20, mec="white", label="пыль (закон поглощения Gaia)")
ax.plot(*comb["teff"][::-1], "s", color="#3a3a9a", ms=11, mec="white", label="изменение температуры (≈ чёрное тело)")
ax.plot(1, 1, "X", color="#555", ms=12, label="серое изменение (без цвета)")
ax.plot([], [], "o", color="#777", mfc="white", mew=1.5, ms=7, label="тренды звёзд без пыли (полые)")
ax.set_xlabel("ΔRP / ΔG избыточных трендов")
ax.set_ylabel("ΔBP / ΔG избыточных трендов")
ax.set_xlim(0.2, 1.15)
ax.set_ylim(0.2, 2.1)
ax.grid(alpha=0.25)
ax.legend(fontsize=8, frameon=False, loc="upper left")
ax.set_title("Цвет избыточных трендов за облаками (стопка пар с тем же G и цветом)", fontsize=10)
fig.tight_layout()
fig.savefig(OUT / "chroma.png", dpi=150)
print("ok")
