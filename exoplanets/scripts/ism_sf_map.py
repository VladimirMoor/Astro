"""Карта составляющей, не зависящей от скорости (часть 24 REPORT.md). Поля Змееносца, Волка, Хамелеона и Ориона A
режутся на клетки по прямому восхождению и склонению так, чтобы в клетке было ≥ 400 пар (квантили по RA, затем по Dec).
В клетке: Δχ²_σ = χ²(σ = 0) − min χ²(σ) и амплитуда A при σ = 0. Рисунок: звёзды за облаком (серые), клетки цветом
по Δχ²_σ, контуры поглощения E(BP−RP) звёзд за облаком. Выход: sf_map.json, sf_map.png."""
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

SIG = [0, 2.5, 5, 10, 20, 30, 40, 60]
CLOUDS = {"ophiuchus": (2, 2), "lupus": (2, 2), "chamaeleon": (4, 3), "orionA": (3, 2)}
NAME = {"ophiuchus": "Змееносец", "lupus": "Волк", "chamaeleon": "Хамелеон", "orionA": "Орион A"}


def cells(n, nx, ny):
    s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
    ra, de = s["ra"][a], s["dec"][a]
    if np.ptp(ra) > 180:
        ra = (ra + 180) % 360 - 180
    xq = np.quantile(ra, np.linspace(0, 1, nx + 1))
    out = []
    for i in range(nx):
        mx = (ra >= xq[i]) & (ra <= xq[i + 1])
        yq = np.quantile(de[mx], np.linspace(0, 1, ny + 1))
        for j in range(ny):
            box = (xq[i], xq[i + 1], yq[j], yq[j + 1])

            def sel(s_, a_, b_, box=box):
                r = s_["ra"][a_]
                r = (r + 180) % 360 - 180 if np.ptp(s_["ra"][a_]) > 180 else r
                return (r >= box[0]) & (r <= box[1]) & (s_["dec"][a_] >= box[2]) & (s_["dec"][a_] <= box[3])
            m = sel(s, a, b)
            ch, A = [], None
            for sg in SIG:
                f = S.fit(S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", sig_pm=sg, sel=sel), "dx", 15.0, 0.3)
                ch.append(f["chi2"])
                if sg == 0:
                    A = float(list(f["A"].values())[0])
            out.append({"box": [float(x) for x in box], "pairs": int(m.sum()), "dchi": float(ch[0] - min(ch)),
                        "sig_kms": SIG[int(np.argmin(ch))] * 4.74 * S.CLOUD[n][1] / 1000, "A": A,
                        "E": float(np.median(s["ebpminrp"][a][m]))})
            print(f"{n:11s} клетка {i},{j}: пар {m.sum():5d}, E {out[-1]['E']:.2f}, A {A:5.1f}, Δχ²_σ {out[-1]['dchi']:5.1f}, σ {out[-1]['sig_kms']:.0f} км/с", flush=True)
    return out, (ra, de, s["ebpminrp"][a])


if __name__ == "__main__":
    res = {}
    fig, axs = plt.subplots(2, 2, figsize=(11, 9))
    for ax, (n, (nx, ny)) in zip(axs.flat, CLOUDS.items()):
        c, (ra, de, e) = cells(n, nx, ny)
        res[n] = c
        ax.scatter(ra, de, s=0.3, c=e, cmap="Greys", vmin=0.3, vmax=1.5, alpha=0.5, rasterized=True)
        for r in c:
            x0, x1, y0, y1 = r["box"]
            col = plt.cm.magma_r(min(r["dchi"] / 20, 1))
            ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fc=col, ec="k", lw=0.6, alpha=0.55))
            ax.text((x0 + x1) / 2, (y0 + y1) / 2, f"{r['dchi']:.0f}\n{r['sig_kms']:.0f} км/с", ha="center", va="center", fontsize=7)
        ax.invert_xaxis()
        ax.set_title(NAME[n], fontsize=10)
        ax.set_xlabel("RA, °")
        ax.set_ylabel("Dec, °")
    fig.suptitle("Где изменения пыли растут со временем, но не со сдвигом луча: Δχ² модели с перестройкой (цвет клетки)\n"
                 "и её скорость; точки — звёзды за облаком, темнее — сильнее покраснение", fontsize=10)
    fig.tight_layout()
    fig.savefig(S.OUT / "sf_map.png", dpi=120)
    json.dump(res, open(S.OUT / "sf_map.json", "w"), indent=1)
