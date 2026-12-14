"""Рисунок к results/ism_trends/REPORT.md: избыток долгих трендов блеска G (ммаг/год) против
покраснения облака вокруг звезды и против смещения луча зрения в облаке Δx (Телец и Персей)."""
import json
import pathlib

import matplotlib
import matplotlib.ticker
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
COL = {"taurus": "#2a6fb0", "perseus": "#d9822b"}
LAB = {"taurus": "Телец (140 пк)", "perseus": "Персей (300 пк)"}

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
for name in ("taurus", "perseus"):
    env = json.load(open(OUT / f"{name}_env.json"))["env"]
    x = [r["Eenv_med"] for r in env]
    ax[0].errorbar(x, [r["excess"] for r in env], [r["excess_err"] for r in env], fmt="o-", color=COL[name],
                   ms=6, lw=2, capsize=3, label=LAB[name])
    dx = json.load(open(OUT / f"{name}_dx.json"))
    for (e0, mk, ls, col) in ((0.6, "o", "-", COL[name]), (0.0, "s", ":", "#8a8a8a")):
        for d0 in (300.0, 900.0):
            rr = [r for r in dx if r["E"][0] == e0 and r["d"][0] == d0]
            if not rr:
                continue
            lab = None
            if e0 == 0.6 and d0 == 300.0:
                lab = f"{LAB[name]}, E > 0,6"
            if e0 == 0.0 and d0 == 300.0 and name == "taurus":
                lab = "без облака, E < 0,35 (оба)"
            ax[1].errorbar([r["dx_au"] for r in rr], [r["excess"] for r in rr], [r["excess_err"] for r in rr],
                           fmt=mk + ls, color=col, ms=5, lw=1.8, capsize=3, label=lab,
                           mfc=col if d0 == 300.0 else "white")
ax[0].set_xlabel("покраснение облака вокруг звезды E(BP−RP)\n(медиана соседей в радиусе 6′)")
ax[0].set_ylabel("собственный разброс трендов блеска G, ммаг/год")
ax[0].set_title("Тренды растут с покраснением облака", fontsize=10)
ax[0].legend(fontsize=8, frameon=False)
ax[1].set_xscale("log"); ax[1].set_yscale("log")
xs = np.array([6, 30])
ax[1].plot(xs, 0.5 * (xs / 7) ** 0.4, "k--", lw=1)
ax[1].text(18, 0.5 * (18 / 7) ** 0.4 * 1.06, "∝ Δx^0,4", fontsize=8)
ax[1].set_xlabel("смещение луча зрения в облаке за 5,5 года Δx, а.е.")
ax[1].set_title("…и со смещением луча в облаке\n(залитые: 300–900 пк, пустые: 900–1800 пк)", fontsize=10)
ax[1].set_xticks([5, 10, 20, 30]); ax[1].set_xticklabels(["5", "10", "20", "30"])
ax[1].set_yticks([0.2, 0.3, 0.5, 0.7, 1.0]); ax[1].set_yticklabels(["0,2", "0,3", "0,5", "0,7", "1,0"])
ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].legend(fontsize=7.5, frameon=False, loc="upper left")
for a in ax:
    a.grid(alpha=0.25, lw=0.6)
fig.text(0.01, 0.01, "Gaia DR4 эпохальная фотометрия; звёзды G 11–17, параллакс/ошибка > 5, не VARIABLE; ошибки — бутстреп. "
         "Пол ~0,25–0,3 ммаг/год — собственная переменность звёзд.", fontsize=7, color="#555")
plt.tight_layout(rect=(0, 0.04, 1, 1))
plt.savefig(OUT / "ism_trends.png", dpi=130)
