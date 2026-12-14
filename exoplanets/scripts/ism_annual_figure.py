"""Рисунок к части 22 REPORT.md: «годичный параллакс» пылевого экрана. Избыток SF (за облаком − партнёр), делённый
на амплитуду облака, в узких окнах интервалов 0,5, 1, …, 3 года; среднее по облакам с весами, медленная и средняя трети.
Сплошная линия — модель с параллаксом Gaia, штриховая — только собственное движение (монотонный рост)."""
import json
import pathlib

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
d = json.load(open(OUT / "sf_annual.json"))
fin = json.load(open(OUT / "sf_final.json"))["fit_dx_lag0.3"]
beta = fin["slope"]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=False)
for ax, clouds, title in ((axs[0], ["orionA", "perseus", "taurus"], "Орион A, Персей, Телец (медленные облака)"),
                          (axs[1], list(d), "все семь облаков")):
    for g, col, lab in ((0, "#56B4E9", "медленная треть"), (1, "#E69F00", "средняя треть")):
        L, Y, E, M1, M0 = [], [], [], [], []
        for b in range(0, 11, 2):
            y, w, m1, m0, lag = [], [], [], [], []
            for n in clouds:
                A = fin["A"][n]
                ob = {r["bin"]: r for r in d[n]["plx"] if r["group"] == g}
                pm = {r["bin"]: r for r in d[n]["pm_only"] if r["group"] == g}
                if b in ob:
                    y.append(ob[b]["D"] / A)
                    w.append((ob[b]["D_err"] / A) ** -2)
                    m1.append((ob[b]["dx"] / 15) ** (2 * beta))
                    m0.append((pm[b]["dx"] / 15) ** (2 * beta))
                    lag.append(ob[b]["lag"])
            w = np.array(w)
            L.append(np.mean(lag))
            Y.append(np.sum(w * y) / w.sum())
            E.append(w.sum() ** -0.5)
            M1.append(np.sum(w * m1) / w.sum())
            M0.append(np.sum(w * m0) / w.sum())
        off = 0.03 * (g - 0.5)
        ax.errorbar(np.array(L) + off, Y, E, fmt="o", color=col, ms=6, capsize=0, label=f"{lab}: данные")
        ax.plot(L, M1, "-", color=col, lw=1.6, label="модель с параллаксом Gaia")
        ax.plot(L, M0, "--", color=col, lw=1.0, label="без параллакса")
    ax.set_xlabel("интервал между наблюдениями, годы")
    ax.set_title(title, fontsize=10)
    ax.set_xticks([0.5, 1, 1.5, 2, 2.5, 3])
axs[0].set_ylabel("вклад пыли / амплитуда облака")
axs[0].legend(fontsize=7, frameon=False, loc="upper left")
fig.suptitle("Полугодовая «пила» в избытке за облаками (без вычитания общей моды поля; около половины — калибровка Gaia, часть 22)", fontsize=10)
fig.tight_layout()
fig.savefig(OUT / "sf_annual.png", dpi=130)
print("ok")
