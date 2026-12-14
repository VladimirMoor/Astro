"""Рисунок к десятой части REPORT.md: вклад пыли в структурную функцию блеска, делённый на амплитуду облака,
(а) против сдвига луча Δx и (б) против интервала времени Δt; цвет — треть звёзд по скорости относительно облака."""
import json
import pathlib

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
d = json.load(open(OUT / "sf_final.json"))  # без общей моды поля, Δx с движением Gaia, без отсечения выбросов
f = d["fit_dx_lag0.3"]
ft = d["fit_dt_lag0.3"]
fo = d["fit_dx_offset"]
rows = [r for r in d["cells"] if r["lag"] >= 0.3]
COL = ["#56B4E9", "#E69F00", "#882255"]
LAB = ["медленные", "средние", "быстрые"]
MK = {"ophiuchus": "o", "taurus": "s", "cra": "D", "lupus": "^", "chamaeleon": "v", "perseus": "P", "orionA": "X"}
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
for g in range(3):
    rr = [r for r in rows if r["group"] == g]
    for r in rr:
        a = f["A"][r["name"]]
        ax[0].errorbar(r["dx"], r["D"] / a, r["D_err"] / a, fmt=MK[r["name"]], color=COL[g], ms=5, capsize=0, lw=0.8, alpha=0.85)
        at = ft["A"][r["name"]]
        ax[1].errorbar(r["lag"] * (1 + 0.06 * (g - 1)), r["D"] / at, r["D_err"] / at, fmt=MK[r["name"]], color=COL[g], ms=5,
                       capsize=0, lw=0.8, alpha=0.85)
    ax[0].plot([], [], "o", color=COL[g], label=f"{LAB[g]} звёзды (треть по скорости)")
x = np.linspace(0.3, 22, 200)
ax[0].plot(x, (x / 15) ** (2 * f["slope"]), "k-", lw=2, label=f"(Δx/15)^(2β), β = {f['slope']:.2f}".replace(".", ","))
ax[0].set_xlabel("сдвиг луча в облаке за интервал Δx (движение звезды и Gaia), а.е.")
ax[0].set_ylabel("вклад пыли в структурную функцию G\n(за облаком − без пыли) / амплитуда облака")
ax[0].set_title(f"(а) по сдвигу луча: χ² = {f['chi2']:.0f} на {f['dof']}".replace(".", ","), fontsize=10)
ax[0].legend(fontsize=8, frameon=False, loc="upper left")
t = np.linspace(0.25, 5, 200)
ax[1].plot(t, (t / 1.0) ** (2 * ft["slope"]), "k--", lw=1.5)
ax[1].set_xlabel("интервал между наблюдениями Δt, годы")
ax[1].set_title(f"(б) по времени: χ² = {ft['chi2']:.0f} на {ft['dof']} — быстрые звёзды выше медленных".replace(".", ","), fontsize=10)
for a_ in ax:
    a_.axhline(0, color="#999", lw=0.8)
ax[0].set_ylim(-0.3, 2.4)
ax[1].set_ylim(-0.3, 6.5)
fig.suptitle("Блеск звёзд за облаками расходится быстрее у тех, кто быстрее движется относительно облака.\n"
             + f"Со свободным сдвигом на каждый интервал β = {fo['slope']:.2f} ± {fo['slope_err']:.2f}".replace(".", ","), fontsize=10)
fig.subplots_adjust(left=0.08)
fig.tight_layout(rect=(0.01, 0, 1, 1))
fig.savefig(OUT / "sf_fit.png", dpi=150)
print("ok")
