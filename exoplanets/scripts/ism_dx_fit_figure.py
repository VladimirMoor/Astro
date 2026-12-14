"""Рисунок к разделу «Наклон по всем облакам сразу» (results/ism_trends/REPORT.md).

Пары той же G, Teff и log g (dx_fit_teff.json; седьмая часть отчёта).
(а) Вклад пыли в дисперсию трендов G, делённый на амплитуду своего бина покраснения в своём облаке
    (подгонка fit_groups), против смещения луча Δx. Линии — (Δx/15)^(2β) для подгонки, для колмогоровского β = 5/6
    и для β = 0,375 (HI по пульсарам и квазарам).
(б) То же без нормировки для контрольного поля без пыли: Δx «как для» каждого облака (его движение и расстояние)."""
import json
import pathlib

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
FIELDS = {
    "ophiuchus": ("Змееносец", "#0072B2", "o"),
    "taurus": ("Телец", "#E69F00", "s"),
    "cra": ("Южная Корона", "#009E73", "D"),
    "lupus": ("Волк", "#CC79A7", "^"),
    "chamaeleon": ("Хамелеон", "#D55E00", "v"),
    "perseus": ("Персей", "#56B4E9", "P"),
    "orionA": ("Орион A", "#882255", "X"),
}
d = json.load(open(OUT / "dx_fit_teff.json"))
t = json.load(open(OUT / "dx_fit_tests_teff.json"))
f = d["fit_groups"]
beta = f["beta"]

fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1.35, 1]})
for name, (lab, col, mk) in FIELDS.items():
    rr = [r for r in d["cells"] if r["name"] == name]
    norm = np.array([f["A"][f"{name}|{r['e_bin']}"] for r in rr])
    ax[0].errorbar([r["dx"] for r in rr], np.array([r["D"] for r in rr]) / norm, np.array([r["D_err"] for r in rr]) / norm,
                   fmt=mk, color=col, ms=6, capsize=2, lw=1, alpha=0.9, label=lab)
x = np.linspace(1.5, 32, 200)
ax[0].plot(x, (x / 15) ** (2 * beta), "k-", lw=2.2, label=f"подгонка: β = {beta:.2f} ± {f['beta_err']:.2f}".replace(".", ","))
ax[0].plot(x, (x / 15) ** (5 / 3), "--", color="#555", lw=1.5, label="колмогоровская турбулентность, β = 5/6")
ax[0].plot(x, (x / 15) ** 0.75, ":", color="#555", lw=1.8, label="газ HI по пульсарам, β = 0,375")
ax[0].axhline(0, color="#999", lw=0.8)
ax[0].set_xlim(0, 32)
ax[0].set_ylim(-0.3, 3.2)
ax[0].set_xlabel("смещение луча зрения в облаке за 5,5 года Δx, а.е.")
ax[0].set_ylabel("вклад пыли в дисперсию трендов G\n(нормирован на облако и покраснение; 1 при Δx = 15 а.е.)")
ax[0].set_title("(а) вклад пыли растёт со смещением луча ≈ как Δx^(2β)", fontsize=10)
ax[0].legend(fontsize=8, frameon=False, loc="upper left", ncol=2)

ctrl = t["control_cells"]
for name, (lab, col, mk) in FIELDS.items():
    rr = ctrl.get(name, [])
    ax[1].errorbar([r["dx"] for r in rr], [r["D"] for r in rr], [r["D_err"] for r in rr], fmt=mk, color=col, mfc="white",
                   ms=6, capsize=2, lw=1, label=f"Δx как для: {lab}")
ax[1].axhline(0, color="#999", lw=0.8)
ax[1].set_xlabel("«смещение луча» Δx, а.е.")
ax[1].set_ylabel("избыток дисперсии трендов G, (ммаг/год)²")
ax[1].set_title("(б) поле без пыли (b = −74°): избытка нет\n(за облаками при тех же Δx — до 1,5)", fontsize=10)
ax[1].set_ylim(-0.35, 0.5)
ax[1].legend(fontsize=7, frameon=False, loc="upper left", ncol=2)
fig.tight_layout()
fig.savefig(OUT / "dx_fit.png", dpi=150)
print("ok")
