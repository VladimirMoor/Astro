"""Сводный рисунок к части 20 REPORT.md: колебания колонки пыли в долях от поглощения для восьми облаков.
По оси y — rms изменения A_G между двумя эпохами, делённое на A_G облака: √D / (1,9·ΔE·1000); по оси x — сдвиг луча Δx.
Семь плотных облаков — ячейки sf_final.json, тучи Большой Медведицы — sf_uma.json; интервалы ≥ 0,3 года,
только ячейки с D > 2σ. Линия — закон с β = 0,42 при доле 0,45% на 15 а.е."""
import json
import pathlib
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "ism_trends"
cells = json.load(open(OUT / "sf_final.json"))["cells"] + json.load(open(OUT / "sf_uma.json"))["cells"]
fr = json.load(open(OUT / "sf_uma.json"))["frac"]
COL = {"ophiuchus": "#CC6677", "taurus": "#332288", "cra": "#DDCC77", "lupus": "#117733", "chamaeleon": "#88CCEE",
       "perseus": "#882255", "orionA": "#44AA99", "uma_mbm": "#000000"}
LAB = {"ophiuchus": "Змееносец", "taurus": "Телец", "cra": "Южная Корона", "lupus": "Волк", "chamaeleon": "Хамелеон",
       "perseus": "Персей", "orionA": "Орион A", "uma_mbm": "Большая Медведица (полупрозрачное)"}
fig, ax = plt.subplots(figsize=(7.5, 5.2))
for n in COL:
    rr = [r for r in cells if r["name"] == n and r["lag"] >= 0.3 and r["D"] > 2 * r["D_err"]]
    if n == "uma_mbm":
        rr = [r for r in cells if "name" in r and r["name"] == n and r["lag"] >= 0.3 and r["D"] > 2 * r["D_err"]]
    k = 1.9 * fr[n]["dE"] * 1e3
    x = np.array([r["dx"] for r in rr])
    y = 100 * np.sqrt([r["D"] for r in rr]) / k
    ye = 100 * 0.5 * np.array([r["D_err"] / np.sqrt(r["D"]) for r in rr]) / k
    ax.errorbar(x, y, ye, fmt="o" if n != "uma_mbm" else "s", color=COL[n], ms=4 if n != "uma_mbm" else 6, lw=0.7, capsize=0,
                alpha=0.85, label=LAB[n])
xx = np.linspace(0.8, 30, 100)
ax.plot(xx, 0.45 * (xx / 15) ** 0.42, "k--", lw=1.2, label="0,45% · (Δx/15 а.е.)^0,42")
ax.errorbar([7.5], [0.83], yerr=[[0.12], [0]], uplims=[True], fmt="v", color="0.4", ms=7, label="предел Thoraval et al. 1996, MBM 28")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("сдвиг луча в облаке Δx, а.е.")
ax.set_ylabel("rms изменения поглощения / поглощение облака, %")
ax.set_title("Колебания колонки пыли на масштабах а.е. — восемь облаков, Gaia DR4", fontsize=10)
ax.legend(fontsize=7, frameon=False, loc="lower right", ncol=2)
fig.tight_layout()
fig.savefig(OUT / "frac_all.png", dpi=130)
print("ok")
