"""Скорость пыли по самой переменности (пятнадцатая часть REPORT.md).
Предполагаемое собственное движение пылевого экрана (μ_α*, μ_δ) перебирается по сетке вокруг движения облака
(по молодым звёздам). Для каждого значения заново считаются трети скорости и Δx, и подгоняется D = A·(Δx/15)^(2β)
по интервалам ≥ 0,3 года (линейная SF без общей моды, кэш sf4ms, без отсечения). Минимум χ² — движение того, что
меняет блеск. Если он совпадает с движением облака — сигнал создаёт именно облако.
Отдельно для ближней и дальней половины звёзд (по расстоянию).
Запуск: <python> scripts/ism_sf_pmscan.py [облака]. Выход: sf_pmscan.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_sf_tension import SUBSETS  # noqa: E402

STEP, HALF = 2.5, 20.0
grid = np.arange(-HALF, HALF + 1e-9, STEP)
names = sys.argv[1:] or list(S.CLOUD)
f = S.OUT / "sf_pmscan.json"
res = json.load(open(f)) if f.exists() else {}
for n in names:
    (px, py), dc = S.CLOUD[n]
    for sub in ("all", "near", "far"):
        key = f"{n}_{sub}"
        if key in res:
            continue
        chi = np.full((len(grid), len(grid)), np.nan)
        beta = np.full_like(chi, np.nan)
        dof = None
        for i, ox in enumerate(grid):
            for j, oy in enumerate(grid):
                rows = S.cloud_cells2(n, nboot=20, clip=1e9, cache="sf4ms", pm=(px + ox, py + oy), sel=SUBSETS[sub])
                try:
                    r = S.fit(rows, "dx", 15.0, 0.3)
                except Exception:
                    continue
                chi[i, j], beta[i, j], dof = r["chi2"], r["slope"], r["dof"]
        k = np.unravel_index(np.nanargmin(chi), chi.shape)
        c0 = chi[grid.size // 2, grid.size // 2]
        scale = max(np.nanmin(chi) / dof, 1.0)
        ok = (chi - np.nanmin(chi)) / scale < 2.3
        res[key] = {"pm_cloud": [px, py], "grid": grid.tolist(), "chi2": chi.tolist(), "beta": beta.tolist(), "dof": dof,
                    "best_offset": [float(grid[k[0]]), float(grid[k[1]])], "chi2_min": float(np.nanmin(chi)), "chi2_cloud": float(c0),
                    "beta_best": float(beta[k]), "beta_cloud": float(beta[grid.size // 2, grid.size // 2]),
                    "ci_ra": [float(grid[ok.any(1)].min()), float(grid[ok.any(1)].max())],
                    "ci_dec": [float(grid[ok.any(0)].min()), float(grid[ok.any(0)].max())]}
        print(f"{key:18s} лучший сдвиг движения ({grid[k[0]]:+.1f}, {grid[k[1]]:+.1f}) сд/год, область 1σ по α {res[key]['ci_ra']}, по δ {res[key]['ci_dec']}; "
              f"χ² мин {np.nanmin(chi):.1f} / облако {c0:.1f} (dof {dof}); β там {beta[k]:.2f} / {res[key]['beta_cloud']:.2f}", flush=True)
        json.dump(res, open(f, "w"), indent=1)
