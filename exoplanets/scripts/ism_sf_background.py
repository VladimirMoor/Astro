"""Гипотеза «фон туманности» (часть 21 REPORT.md). В ярких туманностях фон в окнах Gaia оценивается хуже, и ошибка
может медленно меняться за время миссии; звёзды за облаком (большой E) сидят на ярком фоне, партнёры — нет. Такая
добавка не зависит от скорости звезды. Проверка: у звёзд за облаком при том же E делим пары по остатку яркости пыли
Planck 353 ГГц (lg I − подгонка lg I по E внутри облака): яркий фон против тусклого; сравниваем β_v, β_t и отношение
«быстрые/медленные». Линейная SF без общей моды, без отсечения. Выход: sf_background.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402


def sel_bg(name, upper):
    z = np.load(S.CACHE / f"{name}_planck.npz")
    o = np.argsort(z["source_id"])
    zid, I = z["source_id"][o], z["I"][o]

    def f(s, a, b):
        j = np.clip(np.searchsorted(zid, s["source_id"][a]), 0, len(zid) - 1)
        ok = (zid[j] == s["source_id"][a]) & (I[j] > 0)
        li = np.where(ok, np.log10(np.where(ok, I[j], 1)), np.nan)
        e = s["ebpminrp"][a]
        k = ok & np.isfinite(e)
        c = np.polyfit(e[k], li[k], 1)
        r = li - np.polyval(c, e)
        med = np.nanmedian(r[k])
        return k & ((r > med) if upper else (r <= med))
    return f


if __name__ == "__main__":
    res = {}
    for lab, up in (("bg_faint", False), ("bg_bright", True)):
        rows = []
        for n in S.CLOUD:
            rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=sel_bg(n, up))
        r = E.exponents(rows)
        r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
        C = {(x["name"], x["group"], x["bin"]): x for x in rows}
        rat = []
        for n in S.CLOUD:
            for b in (7, 8, 9):
                if (n, 0, b) in C and (n, 2, b) in C and C[(n, 0, b)]["D"] > 0:
                    rat.append((C[(n, 2, b)]["D"] - C[(n, 0, b)]["D"], np.hypot(C[(n, 2, b)]["D_err"], C[(n, 0, b)]["D_err"]), C[(n, 0, b)]["D"]))
        rat = np.array(rat)
        w = rat[:, 1] ** -2
        r["fast_minus_slow_long"] = [float((w * rat[:, 0]).sum() / w.sum()), float(w.sum() ** -0.5)]
        r["slow_long_mean"] = float(np.mean(rat[:, 2]))
        r["cells"] = rows
        res[lab] = r
        print(f"{lab}: β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {r['diff_separate']['beta_t']:.3f} ± {r['diff_separate']['err_t']:.3f}, "
              f"по Δx {r['fit_dx']['slope']:.3f} (χ² {r['fit_dx']['chi2']:.0f}, по Δt {r['fit_dt']['chi2']:.0f}); на 3–5 годах: медленные {r['slow_long_mean']:.1f}, "
              f"быстрые − медленные {r['fast_minus_slow_long'][0]:.1f} ± {r['fast_minus_slow_long'][1]:.1f}; A: " + ", ".join(f"{k} {v:.1f}" for k, v in r["fit_dx"]["A"].items()), flush=True)
    json.dump(res, open(S.OUT / "sf_background.json", "w"), indent=1)
