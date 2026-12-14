"""Разброс движений пыли σ (часть 21 REPORT.md). Модель «незамёрзшего» экрана: разные части пыли на луче движутся
с разбросом σ (сд/год) вокруг движения облака, поэтому к относительной скорости звезды добавляется σ в квадратуре:
Δx² = (1 − f)²·ΔO² + … + d_c²·(|μ − μ_облака|² + σ²)·Δt². При большом σ скорость звезды перестаёт различаться,
и модель переходит в модель по Δt. Трети по скорости при этом не меняются (нет шума перегруппировки).
Профиль χ² по σ для каждого облака; та же процедура на искусственной пыли (заложено σ = 0).
Выход: sf_sigma.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_inject as I  # noqa: E402

S.CLOUD["uma_mbm"] = ((-23.5, -24.7), 110)
SIG = [0, 2.5, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40, 60]
res = {}
for src in ("data", "inject_b0.38_clumpy", "inject_b0.38_gauss"):
    res[src] = {}
    for n in S.CLOUD:
        if src != "data" and n == "uma_mbm":
            continue
        prof = []
        for sg in SIG:
            if src == "data":
                rows = S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sig_pm=sg)
            else:
                rows = I.cells(n, src.split("_", 1)[1], "ms", 1e9, nboot=60, sig_pm=sg)
            f = S.fit(rows, "dx", 15.0, 0.3)
            prof.append((sg, f["chi2"], f["dof"], f["slope"]))
        c = np.array([q[1] for q in prof])
        i = int(np.argmin(c))
        sc = max(c[i] / prof[i][2], 1)
        ok = (c - c[i]) / sc < 1
        dc = S.CLOUD[n][1]
        res[src][n] = {"profile": prof, "sig_best": SIG[i], "sig_1sigma": [SIG[int(np.flatnonzero(ok).min())], SIG[int(np.flatnonzero(ok).max())]],
                       "chi2_0": float(c[0]), "chi2_min": float(c[i]), "kms_per_masyr": 4.74 * dc / 1000}
        print(f"{src:20s} {n:11s} σ {SIG[i]:5.1f} сд/год ({SIG[i] * 4.74 * dc / 1000:4.1f} км/с), 1σ {res[src][n]['sig_1sigma']}; χ² при 0: {c[0]:.1f}, мин {c[i]:.1f}; β при мин {prof[i][3]:.2f}", flush=True)
json.dump(res, open(S.OUT / "sf_sigma.json", "w"), indent=1)
