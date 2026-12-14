"""Вес параллакса Gaia в сдвиге луча (часть 22 REPORT.md). В Δx параллактическая часть f·ΔO⊥ умножается на w;
w = 0 — пыль не чувствует годичного движения телескопа, w = 1 — геометрия как есть. Узкие окна интервалов
(кэш annual), линейная SF, общая подгонка D = A_облако·(Δx/15)^(2β) по всем облакам, профиль χ² по w.
То же на искусственной пыли не делается: кэш annual есть только для данных. Выход: sf_plxscan.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_annual as AN  # noqa: E402

S.EDGES, S.NB = AN.EDGES_A, len(AN.EDGES_A) - 1
W = [0, 0.5, 1, 1.5, 2, 2.5, 3, 4]
prof = []
for w in W:
    rows = []
    for n in S.CLOUD:
        rows += [r for r in S.cloud_cells2(n, nboot=40, clip=1e9, cache="annual", plx_w=w) if r["bin"] in AN.WIN]
    f = S.fit(rows, "dx", 15.0, 0.3)
    prof.append({"w": w, "chi2": f["chi2"], "dof": f["dof"], "beta": f["slope"]})
    print(f"w {w:.1f}: χ² {f['chi2']:.1f}/{f['dof']}, β {f['slope']:.3f}", flush=True)
json.dump(prof, open(S.OUT / "sf_plxscan.json", "w"), indent=1)
