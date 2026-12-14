"""Рисунок к results/ism_trends/REPORT.md: избыток долгих трендов блеска G (ммаг/год) у звёзд за облаками
против покраснения облака вокруг звезды, против смещения луча зрения в облаке Δx и в парах «за облаком /
без пыли» с тем же G и наблюдаемым цветом. Все облака и контрольное поле у южного полюса Галактики."""
import json
import pathlib

import matplotlib
import matplotlib.ticker
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
# имя: (подпись, цвет, маркер); порядок — по расстоянию облака
FIELDS = {
    "ophiuchus": ("Змееносец, 140 пк", "#0072B2", "o"),
    "taurus": ("Телец, 140 пк", "#E69F00", "s"),
    "cra": ("Южная Корона, 150 пк", "#009E73", "D"),
    "lupus": ("Волк, 155 пк", "#CC79A7", "^"),
    "chamaeleon": ("Хамелеон, 190 пк", "#D55E00", "v"),
    "perseus": ("Персей, 300 пк", "#56B4E9", "P"),
    "orionA": ("Орион A, 400 пк", "#882255", "X"),
}
CTRL = ("ctrl_hilat", "контроль без пыли (b = −74°)", "#8a8a8a", "o")


def have(name, kind):
    return (OUT / f"{name}_{kind}.json").exists()


fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw={"width_ratios": [1.1, 1.1, 0.9]})

# (а) избыток против покраснения облака вокруг
for name, (lab, col, mk) in FIELDS.items():
    if not have(name, "env"):
        continue
    env = json.load(open(OUT / f"{name}_env.json"))["env"]
    ax[0].errorbar([r["Eenv_med"] for r in env], [r["excess"] for r in env], [r["excess_err"] for r in env],
                   fmt=mk + "-", color=col, ms=6, lw=1.8, capsize=2, label=lab)
if have(CTRL[0], "env"):
    env = json.load(open(OUT / f"{CTRL[0]}_env.json"))["env"]
    ax[0].errorbar([r["Eenv_med"] for r in env], [r["excess"] for r in env], [r["excess_err"] for r in env],
                   fmt="o", color=CTRL[2], ms=8, mfc="white", mew=2, label=CTRL[1])
ax[0].set_xlabel("покраснение облака вокруг звезды E(BP−RP)\n(медиана соседей в радиусе 6′)")
ax[0].set_ylabel("собственный разброс трендов блеска G, ммаг/год")
ax[0].set_title("(а) тренды растут с покраснением облака", fontsize=10)
ax[0].set_ylim(0, 1.9)
ax[0].legend(fontsize=7.5, frameon=False, loc="upper left")


# (б) избыток против смещения луча, звёзды 300–900 пк с наибольшим покраснением, где есть ≥150 звёзд в ячейке
def dx_rows(name):
    dx = json.load(open(OUT / f"{name}_dx.json"))
    for e0 in (0.6, 0.35):
        for d0 in (300.0, 900.0):
            rr = [r for r in dx if r["E"][0] == e0 and r["d"][0] == d0]
            if rr:
                return rr, e0, d0
    return [], None, None


for name, (lab, col, mk) in FIELDS.items():
    if not have(name, "dx"):
        continue
    rr, e0, d0 = dx_rows(name)
    if rr:
        note = "" if (e0, d0) == (0.6, 300.0) else f" (E>{e0:g}, {d0:.0f}+ пк)".replace(".", ",")
        ax[1].errorbar([r["dx_au"] for r in rr], [r["excess"] for r in rr], [r["excess_err"] for r in rr],
                       fmt=mk + "-", color=col, ms=6, lw=1.8, capsize=2, label=lab.split(",")[0] + note)
if have(CTRL[0], "dx"):
    rr = [r for r in json.load(open(OUT / f"{CTRL[0]}_dx.json")) if r["d"][0] == 300.0]
    ax[1].errorbar([r["dx_au"] for r in rr], [r["excess"] for r in rr], [r["excess_err"] for r in rr],
                   fmt="o--", color=CTRL[2], ms=7, mfc="white", mew=2, lw=1.5, label="контроль (Δx = |μ|·150 пк·T)")
ax[1].set_xscale("log"); ax[1].set_yscale("log")
xs = np.array([13, 30])
ax[1].plot(xs, 1.1 * (xs / 13) ** 0.4, "k--", lw=1)
ax[1].text(15, 1.1 * (15 / 13) ** 0.4 * 1.06, "∝ Δx^0,4", fontsize=8)
ax[1].set_ylim(0.35, 1.75)
ax[1].set_xlabel("смещение луча зрения в облаке за 5,5 года Δx, а.е.")
ax[1].set_title("(б) …и со смещением луча в облаке\n(звёзды 300–900 пк, E > 0,6)", fontsize=10)
ax[1].set_xticks([5, 10, 20, 30]); ax[1].set_xticklabels(["5", "10", "20", "30"])
ax[1].set_yticks([0.4, 0.5, 0.7, 1.0, 1.5]); ax[1].set_yticklabels(["0,4", "0,5", "0,7", "1,0", "1,5"])
ax[1].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax[1].legend(fontsize=7, frameon=False, loc="upper left")

# (в) отношение избытков в парах (тот же G и наблюдаемый цвет)
names = [n for n in FIELDS if have(n, "matched")] + ([CTRL[0]] if have(CTRL[0], "matched") else [])
for k, name in enumerate(names):
    r = json.load(open(OUT / f"{name}_matched.json"))
    lab, col, mk = FIELDS[name] if name in FIELDS else CTRL[1:]
    ax[2].errorbar(r["ratio"], k, xerr=r["ratio_err"], fmt=mk, color=col, ms=8, capsize=3,
                   mfc="white" if name == CTRL[0] else col, mew=2)
    ax[2].text(r["ratio"] + r["ratio_err"] + 0.08, k, f"{r['n_pairs']} пар", va="center", fontsize=7, color="#555")
ax[2].set_yticks(range(len(names)))
ax[2].set_yticklabels([FIELDS[n][0].split(",")[0] if n in FIELDS else "контроль\n(E 0,23 против 0,08)" for n in names],
                      fontsize=8)
ax[2].invert_yaxis()
ax[2].axvline(1, color="k", lw=1)
ax[2].set_xlim(0.5, 4.0)
ax[2].set_xlabel("во сколько раз избыток трендов больше\nу звёзд за облаком (E > 0,5), чем у пар без пыли")
ax[2].set_title("(в) пары с тем же G и цветом BP−RP", fontsize=10)
for a in ax:
    a.grid(alpha=0.25, lw=0.6)
fig.text(0.01, 0.01, "Gaia DR4 эпохальная фотометрия (массовое хранилище CDN); звёзды G 11–17, параллакс/ошибка > 5, "
         "дальше 400 пк (б: 300 пк), не VARIABLE, RUWE < 1,4; ошибки — бутстреп.\nУровень без пыли различается "
         "от поля к полю (0,2–0,5 ммаг/год), поэтому сравнивается рост внутри поля.", fontsize=7, color="#555")
plt.tight_layout(rect=(0, 0.06, 1, 1))
plt.savefig(OUT / "ism_trends.png", dpi=130)
