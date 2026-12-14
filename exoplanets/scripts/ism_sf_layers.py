"""Гипотеза «пыль на других расстояниях» (часть 19 REPORT.md). По карте Edenhofer et al. 2024 (кэш <name>_eh.npz,
scripts/ism_edenhofer.py) для каждой звезды за облаком известна доля покраснения в самом облаке f = e_cloud/e_total.
Если составляющую, растущую со временем и слабо зависящую от скорости относительно облака, даёт пыль вне облака,
расхождение β_t − β_v должно быть больше у звёзд с малой долей f. Пары делятся пополам по медиане f в облаке.
Линейная SF без общей моды (sf4ms), без отсечения. Выход: sf_layers.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_exponents as E  # noqa: E402


def sel_f(name, upper):
    z = np.load(S.CACHE / f"{name}_eh.npz")
    o = np.argsort(z["source_id"])
    zid = z["source_id"][o]
    f = (z["e_cloud"] / np.maximum(z["e_total"], 1e-6))[o]

    def g(s, a, b):
        j = np.clip(np.searchsorted(zid, s["source_id"][a]), 0, len(zid) - 1)
        ok = zid[j] == s["source_id"][a]
        x = np.where(ok, f[j], np.nan)
        med = np.nanmedian(x)
        return ok & ((x > med) if upper else (x <= med))
    return g


res = {}
for n in S.CLOUD:
    z = np.load(S.CACHE / f"{n}_eh.npz")
    fr = z["e_cloud"] / np.maximum(z["e_total"], 1e-6)
    print(f"{n:11s} доля в облаке: медиана {np.nanmedian(fr):.2f}, 16–84% {np.nanpercentile(fr, 16):.2f}–{np.nanpercentile(fr, 84):.2f}", flush=True)
for lab, up in (("f_low", False), ("f_high", True)):
    rows = []
    for n in S.CLOUD:
        rows += S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sel=sel_f(n, up))
    r = E.exponents(rows)
    r["fit_dx"], r["fit_dt"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
    res[lab] = r
    print(f"{lab}: β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f}, β_t {r['diff_separate']['beta_t']:.3f} ± {r['diff_separate']['err_t']:.3f}, "
          f"по Δx {r['fit_dx']['slope']:.3f} (χ² {r['fit_dx']['chi2']:.0f}, по Δt {r['fit_dt']['chi2']:.0f}); A: "
          + ", ".join(f"{k} {v:.1f}" for k, v in r["fit_dx"]["A"].items()), flush=True)
json.dump(res, open(S.OUT / "sf_layers.json", "w"), indent=1)
