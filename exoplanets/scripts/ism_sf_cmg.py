"""Общая мода по цвету и яркости (часть 23 REPORT.md). Остаток расхождения β_v/β_t (составляющая, не зависящая от
скорости, сильнее всего в Змееносце и Волке и у ярких звёзд) может быть калибровкой, зависящей и от цвета, и от G:
вычитание общей моды только по цвету (кэш sf4ms) её не убирает. Здесь общая мода — по бинам BP−RP 0,1 и G
(S.GBINS), кэш sf4gms. Сравнение β_v, β_t, β по Δx/Δt и отношения «быстрые/медленные» на 3–5 годах с sf4ms.
Выход: sf_cmg.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402

beta_ref = 0.42
res = {}
for n in S.CLOUD:
    S.compute_sf4(n, gbin=True, est="ms")
for cache in ("sf4ms", "sf4gms"):
    rows = []
    for n in S.CLOUD:
        rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache=cache)
    r = E.exponents(rows)
    r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
    C = {(x["name"], x["group"], x["bin"]): x for x in rows}
    ratio = {}
    for n in S.CLOUD:
        mr, er = [], []
        for b in (7, 8):
            lo, hi = C.get((n, 0, b)), C.get((n, 2, b))
            if lo and hi and lo["D"] > 0:
                mr.append(hi["D"] / lo["D"])
                er.append(mr[-1] * np.hypot(hi["D_err"] / hi["D"], lo["D_err"] / lo["D"]))
                exp = (hi["dx"] / lo["dx"]) ** (2 * beta_ref)
        ratio[n] = [float(np.mean(mr)), float(np.sqrt(np.sum(np.square(er))) / len(er)), float(exp)]
    r["ratio"] = ratio
    r["cells"] = rows
    res[cache] = r
    ds = r["diff_separate"]
    print(f"{cache}: β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f}; по Δx β {r['fit_dx']['slope']:.3f} χ² {r['fit_dx']['chi2']:.0f}, по Δt χ² {r['fit_dt']['chi2']:.0f}", flush=True)
    print("   быстрые/медленные (3–4 года), измерено / ожидалось: " + ", ".join(f"{k} {v[0]:.2f}±{v[1]:.2f}/{v[2]:.2f}" for k, v in ratio.items()), flush=True)
json.dump(res, open(S.OUT / "sf_cmg.json", "w"), indent=1)
