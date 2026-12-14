"""Пылевая часть структурной функции по цвету (двенадцатая часть REPORT.md).

В каждой ячейке (облако × треть скорости × интервал) избыток состоит из пыли (цвет k_BP/k_G = 1,33) и приборной
добавки с цветом c_i ≈ 2,3 (одиннадцатая часть: цвет части, не зависящей от скорости). Тогда
  D_G = d + i,  Cov_BG = 1,33·d + c_i·i   =>   d = (Cov_BG − c_i·D_G) / (1,33 − c_i).
По d подгоняется закон сдвига луча. Если β, полученный так, не зависит от порога отсечения выбросов (8σ и 20σ),
систематика β (0,33–0,63) — от приборной части. Вход: sf_colour_cells4.json, sf_colour_cells4_c20.json
(кривые без общей моды поля). Выход: sf_dustpart.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_sf import fit, fit_offset  # noqa: E402

OUT = ROOT / "results" / "ism_trends"
K_BP = 1.33
res = {}
for suf, lab in (("4", "8σ"), ("4_c20", "20σ")):
    cells = json.load(open(OUT / f"sf_colour_cells{suf}.json"))["cells"]
    for ci in (2.0, 2.3, 2.6):
        rows = []
        for c in cells:
            D, C = np.array(c["D"]), np.array(c["cov"])
            d = (D[1] - ci * D[0]) / (K_BP - ci)
            var = (C[1, 1] + ci ** 2 * C[0, 0] - 2 * ci * C[0, 1]) / (K_BP - ci) ** 2
            rows.append({"name": c["name"], "bin": c["bin"], "group": c["group"], "lag": c["lag"], "dx": c["dx"],
                         "D": float(d), "D_err": float(np.sqrt(var)), "i": float(D[0] - d)})
        f, ft, fo = fit(rows, "dx", 15.0, 0.3), fit(rows, "lag", 1.0, 0.3), fit_offset(rows, 0.3)
        res[f"{lab}_ci{ci}"] = {"dx": f, "dt": ft, "offset": fo, "cells": rows}
        print(f"{lab}, c_i = {ci}: пыль по Δx β {f['slope']:.3f} ± {f['slope_err']:.3f} χ² {f['chi2']:.0f}/{f['dof']};  по Δt χ² {ft['chi2']:.0f};  "
              f"со сдвигом β {fo['slope']:.3f} ± {fo['slope_err']:.3f} χ² {fo['chi2']:.0f}/{fo['dof']}, медианный сдвиг {fo['offset_median']:.2f}", flush=True)
json.dump(res, open(OUT / "sf_dustpart.json", "w"), indent=1)
