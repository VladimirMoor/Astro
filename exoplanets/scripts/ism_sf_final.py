"""Итоговая структурная функция (тринадцатая часть REPORT.md): кривые без общей моды поля, линейная оценка SF (кэш sf4ms), Δx с движением
Gaia, без отсечения выбросов (хвост — в основном пыль, см. sf_tail_trends.json). Выход: sf_final.json (ячейки и подгонки),
по нему строятся sf_fit.png и график на сайте."""
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

rows = []
for n in S.CLOUD:
    rows += S.cloud_cells2(n, clip=1e9, cache="sf4ms")
res = {"cells": rows, "fit_dx_lag0.3": S.fit(rows, "dx", 15.0, 0.3), "fit_dt_lag0.3": S.fit(rows, "lag", 1.0, 0.3),
       "fit_dx_lag0.1": S.fit(rows, "dx", 15.0, 0.1), "fit_dx_offset": S.fit_offset(rows, 0.3)}
for rot in (90, 180):
    rr = []
    for n in S.CLOUD:
        rr += S.cloud_cells2(n, clip=1e9, cache="sf4ms", rot=rot, nboot=50)
    res[f"rot{rot}"] = {"dx": S.fit(rr, "dx", 15.0, 0.3), "offset": S.fit_offset(rr, 0.3)}
for k in ("fit_dx_lag0.1", "fit_dx_lag0.3", "fit_dt_lag0.3", "fit_dx_offset"):
    f = res[k]
    print(k, f"{f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}")
for rot in (90, 180):
    print(f"rot{rot}: Δx χ² {res[f'rot{rot}']['dx']['chi2']:.0f}, со сдвигом χ² {res[f'rot{rot}']['offset']['chi2']:.0f}")
json.dump(res, open(S.OUT / "sf_final.json", "w"), indent=1)
