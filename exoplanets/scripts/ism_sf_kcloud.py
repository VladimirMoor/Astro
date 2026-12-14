"""Множитель движения пыли k по каждому облаку (пятнадцатая часть REPORT.md): μ_пыли = k·μ_облака.
Если переменность даёт пыль на расстоянии d_пыли с той же пространственной скоростью, что у облака (в основном
отражение движения Солнца), то k ≈ d_облака / d_пыли. Линейная SF без общей моды, без отсечения, лаги ≥ 0,3 года.
Выход: sf_kcloud.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

K = np.round(np.arange(0.25, 3.01, 0.125), 3)
res = {}
for n in S.CLOUD:
    (px, py), dc = S.CLOUD[n]
    prof = []
    for k in K:
        rows = S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", pm=(k * px, k * py))
        f = S.fit(rows, "dx", 15.0, 0.3)
        prof.append((float(k), f["chi2"], f["dof"], f["slope"]))
    c = np.array([p[1] for p in prof])
    i = int(np.argmin(c))
    sc = max(c[i] / prof[i][2], 1)
    ok = (c - c[i]) / sc < 1
    res[n] = {"profile": prof, "k_best": float(K[i]), "k_1sigma": [float(K[ok].min()), float(K[ok].max())], "d_cloud": dc,
              "d_dust_if_comoving": float(dc / K[i]), "chi2_k1": float(c[np.argmin(np.abs(K - 1))]), "chi2_min": float(c[i])}
    print(f"{n:11s} k {K[i]:.2f} (1σ {K[ok].min():.2f}–{K[ok].max():.2f}); χ² мин {c[i]:.1f}, при k=1 {res[n]['chi2_k1']:.1f}, при k=0,25 {c[0]:.1f}; "
          f"d облака {dc} пк → d пыли {dc / K[i]:.0f} пк", flush=True)
json.dump(res, open(S.OUT / "sf_kcloud.json", "w"), indent=1)
