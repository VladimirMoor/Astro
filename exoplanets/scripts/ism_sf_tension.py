"""Откуда β_t > β_v (пятнадцатая часть REPORT.md). Линейная SF без общей моды (кэш sf4ms), без отсечения.
Гипотезы:
- расстояние: трети скорости смешивают близкие и далёкие звёзды (медленная треть ближе), а у далёких звёзд может быть
  своя добавка, растущая с интервалом. Делим пары пополам по расстоянию звезды за облаком (по медиане в облаке);
- яркость (G) и покраснение E — тем же способом;
- нулевой тест swap: звёзды без пыли (партнёры) группируются по СВОЕМУ движению относительно облака; у них пыли нет,
  поэтому разность третей не должна расти ни со скоростью, ни с интервалом. Рост = кинематическая систематика
  (например, переменность старых, кинематически горячих звёзд), которая есть и у звёзд за облаком.
Выход: sf_tension.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402


def half(key, upper):
    def f(s, a, b):
        x = s[key][a]
        med = np.nanmedian(x)
        return (x > med) if upper else (x <= med)
    return f


SUBSETS = {"all": None, "near": half("dist", False), "far": half("dist", True),
           "bright": half("phot_g_mean_mag", False), "faint": half("phot_g_mean_mag", True),
           "E_low": half("ebpminrp", False), "E_high": half("ebpminrp", True)}

if __name__ == "__main__":
    res = {}
    for lab in list(SUBSETS) + ["swap"]:
        rows = []
        for n in S.CLOUD:
            rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=SUBSETS.get(lab), swap=lab == "swap")
        r = E.exponents(rows)
        r["fit_dx"], r["fit_dt"], r["fit_offset"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3), S.fit_offset(rows, 0.3)
        # разность быстрые − медленные по интервалам (сумма по облакам, вес 1/σ²)
        C = {(x["name"], x["group"], x["bin"]): x for x in rows}
        prof = []
        for k in range(4, S.NB):
            d = [(C[(n, 2, k)]["D"] - C[(n, 0, k)]["D"], np.hypot(C[(n, 2, k)]["D_err"], C[(n, 0, k)]["D_err"]))
                 for n in S.CLOUD if (n, 2, k) in C and (n, 0, k) in C]
            if d:
                w = np.array([1 / e ** 2 for _, e in d])
                prof.append({"bin": k, "diff": float(np.sum(w * np.array([x for x, _ in d])) / w.sum()), "err": float(w.sum() ** -0.5)})
        r["fast_minus_slow"] = prof
        r["cells"] = rows
        res[lab] = r
        ds = r["diff_separate"]
        print(f"{lab:8s} β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f} | β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f} | по Δx {r['fit_dx']['slope']:.3f} ± {r['fit_dx']['slope_err']:.3f} "
              f"(χ² {r['fit_dx']['chi2']:.0f}/{r['fit_dx']['dof']}, Δt {r['fit_dt']['chi2']:.0f}) | со сдвигом {r['fit_offset']['slope']:.3f} | быстрые−медленные: "
              + " ".join(f"{p['diff']:.1f}±{p['err']:.1f}" for p in prof), flush=True)
    json.dump(res, open(S.OUT / "sf_tension.json", "w"), indent=1)
