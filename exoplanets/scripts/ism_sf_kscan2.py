"""Сетка (k, w) для данных и для искусственной пыли (пятнадцатая часть REPORT.md):
k — множитель движения пыли (μ_пыли = k·μ_облака), w — множитель параллактического члена в Δx.
При общей свободной амплитуде важно только отношение двух членов Δx, поэтому k > 1 и w < 1 почти равносильны.
Искусственная пыль (scripts/ism_sf_inject.py, β 0,38 клочковатая, линейная SF) заложена с k = 1, w = 1: если на ней
минимум тоже не в (1, 1), сдвиг — свойство метода, а не пыли. Выход: sf_kscan2.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_inject as I  # noqa: E402

KS = [0.75, 1.0, 1.25, 1.5, 1.75]
WS = [0.0, 0.5, 0.75, 1.0, 1.25]
res = {}
for src in ("data", "inject_b0.38_clumpy", "inject_b0.38_gauss"):
    tab = {}
    for k in KS:
        for w in WS:
            rows = []
            for n in S.CLOUD:
                (px, py), _ = S.CLOUD[n]
                if src == "data":
                    rows += S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", pm=(k * px, k * py), plx_w=w)
                else:
                    rows += I.cells(n, src.split("_", 1)[1], "ms", 1e9, nboot=40, pm=(k * px, k * py), plx_w=w)
            f = S.fit(rows, "dx", 15.0, 0.3)
            tab[f"{k}_{w}"] = {"chi2": f["chi2"], "dof": f["dof"], "beta": f["slope"]}
    best = min(tab, key=lambda q: tab[q]["chi2"])
    res[src] = {"table": tab, "best": best}
    print(src, "лучший (k_w)", best, "χ²", f"{tab[best]['chi2']:.0f}", "| χ² при (1, 1):", f"{tab['1.0_1.0']['chi2']:.0f}", "| (1, 0):", f"{tab['1.0_0.0']['chi2']:.0f}", flush=True)
    for w in WS:
        print("   w", w, " ".join(f"k{k}:{tab[f'{k}_{w}']['chi2']:.0f}" for k in KS), flush=True)
json.dump(res, open(S.OUT / "sf_kscan2.json", "w"), indent=1)
