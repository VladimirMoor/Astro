"""Гипотеза «гиганты» (часть 19 REPORT.md). Пары подобраны по видимому G, Teff и log g (GSP-Phot). Звезда за облаком
при том же видимом G теряет ~A_G ≈ 1,9·E(BP−RP) магнитуд, поэтому при похожем расстоянии она светимее партнёра;
если подбор по log g неточен, за облаком больше гигантов, а у гигантов своя медленная переменность — она растёт со
временем и не зависит от скорости звезды относительно облака.
Проверка: абсолютная величина M_G = G − 5·lg(d/10) − 1,9·E для обеих звёзд пары; избыток D по интервалам
в зависимости от разности ΔM_G (за облаком − партнёр) и от M_G звезды за облаком; и β_v, β_t в половинах по M_G.
Линейная SF без общей моды (sf4ms), без отсечения. Выход: sf_lum.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402


def mg(s, i):
    return s["phot_g_mean_mag"][i] - 5 * np.log10(s["dist"][i] / 10) - 1.9 * s["ebpminrp"][i]


def sel_dm(lo, hi):
    def f(s, a, b):
        d = mg(s, a) - mg(s, b)
        return (d >= lo) & (d < hi)
    return f


def sel_mg(upper):
    def f(s, a, b):
        m = mg(s, a)
        med = np.nanmedian(m)
        return (m > med) if upper else (m <= med)
    return f


res = {"stats": {}}
for n in S.CLOUD:
    s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
    d = mg(s, a) - mg(s, b)
    res["stats"][n] = {"dMG_median": float(np.nanmedian(d)), "dMG_q": np.nanpercentile(d, [16, 84]).tolist(),
                       "MG_behind": float(np.nanmedian(mg(s, a))), "MG_partner": float(np.nanmedian(mg(s, b))),
                       "logg_behind": float(np.nanmedian(s["logg_gspphot"][a])) if "logg_gspphot" in s else None,
                       "logg_partner": float(np.nanmedian(s["logg_gspphot"][b])) if "logg_gspphot" in s else None,
                       "dist_behind": float(np.median(s["dist"][a])), "dist_partner": float(np.median(s["dist"][b]))}
    print(n, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in res["stats"][n].items()}, flush=True)
# избыток по разности M_G (одна группа скоростей), интервалы ~1 и ~4 года
for lab, lo, hi in (("dMG<-1", -9, -1), ("-1..0", -1, 0), ("0..1", 0, 1), ("dMG>1", 1, 9)):
    out = []
    for n in S.CLOUD:
        out += S.cloud_cells2(n, ngroups=1, nboot=60, clip=1e9, cache="sf4ms", sel=sel_dm(lo, hi))
    res[lab] = out
    for b_ in (5, 8):
        rr = [r for r in out if r["bin"] == b_]
        w = np.array([r["D_err"] ** -2 for r in rr])
        D = np.array([r["D"] for r in rr])
        print(f"ΔM_G {lab:7s} лаг-бин {b_}: средний избыток {np.sum(w * D) / w.sum():.2f} ± {w.sum() ** -0.5:.2f} ммаг² (пар {sum(r['n'] for r in rr)})", flush=True)
for lab, up in (("MG_bright", False), ("MG_faint", True)):
    rows = []
    for n in S.CLOUD:
        rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=sel_mg(up))
    r = E.exponents(rows)
    r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
    res[lab] = {k: v for k, v in r.items()}
    print(f"{lab}: β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {r['diff_separate']['beta_t']:.3f} ± {r['diff_separate']['err_t']:.3f}, "
          f"по Δx {r['fit_dx']['slope']:.3f} (χ² {r['fit_dx']['chi2']:.0f}, по Δt {r['fit_dt']['chi2']:.0f})", flush=True)
json.dump(res, open(S.OUT / "sf_lum.json", "w"), indent=1)
