"""Зависимость β структурной функции G (Δx с движением Gaia) от порога отсечения выбросов при усреднении по звёздам.
Выход: results/ism_trends/sf_clip.json."""
import json
import pathlib
import sys

import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ism_sf as S  # noqa: E402
out = {}
for clip in (4.0, 6.0, 8.0, 12.0, 20.0):
    rows = []
    for n in S.CLOUD:
        rows += S.cloud_cells2(n, nboot=50, clip=clip)
    f, fo, ft = S.fit(rows, "dx", 15.0, 0.3), S.fit_offset(rows, 0.3), S.fit(rows, "lag", 1.0, 0.3)
    out[clip] = {"dx": f, "offset": fo, "dt": ft}
    print(f"clip {clip}: β(Δx) {f['slope']:.3f}±{f['slope_err']:.3f} χ² {f['chi2']:.0f}; β(сдвиг) {fo['slope']:.3f}±{fo['slope_err']:.3f} χ² {fo['chi2']:.0f}; Δt χ² {ft['chi2']:.0f}", flush=True)
json.dump(out, open(S.OUT / "sf_clip.json", "w"), indent=1)
