"""Рисунок к пятнадцатой части REPORT.md: χ² подгонки по сдвигу луча в зависимости от множителя движения пыли k
(μ_пыли = k·μ_облака): (а) все облака вместе — данные и искусственная пыль (заложено k = 1); (б) по облакам."""
import json
import pathlib

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "ism_trends"
ks = json.load(open(OUT / "sf_kscan.json"))
k2 = json.load(open(OUT / "sf_kscan2.json"))
kc = json.load(open(OUT / "sf_kcloud.json"))
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8))
p = ks["all"]["profile"]
ax[0].plot([q["k"] for q in p], [q["chi2"] - min(x["chi2"] for x in p) for q in p], "k-o", ms=4, label="данные (w = 1)")
for src, c, lab in (("inject_b0.38_clumpy", "#E69F00", "искусственная клочковатая пыль, β 0,38"), ("inject_b0.38_gauss", "#56B4E9", "искусственная гладкая пыль, β 0,38")):
    t = k2[src]["table"]
    kk = sorted({float(q.split("_")[0]) for q in t})
    y = [t[f"{k}_1.0"]["chi2"] for k in kk]
    ax[0].plot(kk, np.array(y) - min(y), "-s", color=c, ms=4, label=lab)
ax[0].axvline(1, color="0.6", lw=0.8, ls=":")
ax[0].set_xlabel("множитель движения пыли k (μ_пыли = k·μ_облака)")
ax[0].set_ylabel("χ² − минимум")
ax[0].set_ylim(-20, 600)
ax[0].set_title("(а) все облака: k = 0 (пыль неподвижна относительно Солнца) исключено", fontsize=10)
ax[0].legend(fontsize=8, frameon=False)
COL = {"ophiuchus": "#CC6677", "taurus": "#332288", "cra": "#DDCC77", "lupus": "#117733", "chamaeleon": "#88CCEE", "perseus": "#882255", "orionA": "#44AA99"}
for n, v in kc.items():
    pr = np.array(v["profile"])
    ax[1].plot(pr[:, 0], pr[:, 1] - pr[:, 1].min(), "-", color=COL[n], lw=1.6, label=f"{n}: k = {v['k_best']:.2f}".replace(".", ","))
ax[1].axvline(1, color="0.6", lw=0.8, ls=":")
ax[1].set_ylim(-2, 60)
ax[1].set_xlabel("множитель движения пыли k")
ax[1].set_ylabel("χ² − минимум")
ax[1].set_title("(б) по облакам", fontsize=10)
ax[1].legend(fontsize=8, frameon=False, ncol=2)
fig.tight_layout()
fig.savefig(OUT / "sf_kscan.png", dpi=130)
print("ok")
