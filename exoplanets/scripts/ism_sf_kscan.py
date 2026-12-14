"""Скорость пыли одним параметром для всех облаков (пятнадцатая часть REPORT.md): движение пылевого экрана
μ_пыли = k·μ_облака (k = 1 — облако по молодым звёздам, k = 0 — пыль покоится относительно Солнца).
Для каждого k заново считаются трети и Δx, подгонка D = A_облако·(Δx/15)^(2β) по интервалам ≥ 0,3 года; профиль χ².
Отдельно ближняя и дальняя половина звёзд. Линейная SF без общей моды (sf4ms), без отсечения. Выход: sf_kscan.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_sf_tension import SUBSETS  # noqa: E402

K = np.round(np.arange(-0.5, 2.01, 0.125), 3)
res = {}
for sub in ("all", "near", "far"):
    prof = []
    for k in K:
        rows = []
        for n in S.CLOUD:
            (px, py), _ = S.CLOUD[n]
            rows += S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", pm=(k * px, k * py), sel=SUBSETS[sub])
        f = S.fit(rows, "dx", 15.0, 0.3)
        prof.append({"k": float(k), "chi2": f["chi2"], "dof": f["dof"], "beta": f["slope"]})
    c = np.array([p["chi2"] for p in prof])
    i = int(np.argmin(c))
    sc = max(c[i] / prof[i]["dof"], 1)
    ok = (c - c[i]) / sc < 1
    res[sub] = {"profile": prof, "k_best": float(K[i]), "k_1sigma": [float(K[ok].min()), float(K[ok].max())]}
    print(f"{sub:5s} " + " ".join(f"{p['k']:+.2f}:{p['chi2']:.0f}" for p in prof) + f" | лучший k {K[i]:+.2f}, 1σ {res[sub]['k_1sigma']}, β там {prof[i]['beta']:.2f}", flush=True)
json.dump(res, open(S.OUT / "sf_kscan.json", "w"), indent=1)
