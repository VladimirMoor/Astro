"""Хамелеон и Волк с отсечением 8σ (часть 24 REPORT.md): где составляющая и не лечится ли она небольшим
поправлением движения облака. Для частей поля — профиль χ² по σ и сетка сдвигов движения облака ±20 сд/год (шаг 5)
при σ = 0. Если хватает сдвига ≤ 5 сд/год — дело в неточном движении облака; если нужен сдвиг ≳ 15 сд/год,
это то же вырождение с σ (движение выравнивает скорости звёзд). Выход: sf_cha.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

SIG = [0, 2.5, 5, 10, 20, 30, 40]
REG = {"chamaeleon": {"запад RA<160": (0, 160, -90, 0), "Cha I RA 160–170": (160, 170, -90, 0), "восток RA>170": (170, 360, -90, 0), "всё поле": (0, 360, -90, 0)},
       "lupus": {"запад RA<235.7": (0, 235.7, -90, 0), "восток RA>235.7": (235.7, 360, -90, 0), "всё поле": (0, 360, -90, 0)}}
CLIP = 8.0
if __name__ == "__main__":
    res = {}
    for n, regs in REG.items():
        (px, py), dc = S.CLOUD[n]
        for lab, (r0, r1, d0, d1) in regs.items():
            def sel(s, a, b, r0=r0, r1=r1, d0=d0, d1=d1):
                return (s["ra"][a] >= r0) & (s["ra"][a] < r1) & (s["dec"][a] >= d0) & (s["dec"][a] < d1)
            ch = [S.fit(S.cloud_cells2(n, nboot=30, clip=CLIP, cache="sf4ms", sig_pm=sg, sel=sel), "dx", 15.0, 0.3)["chi2"] for sg in SIG]
            G = np.arange(-20, 20.1, 5)
            C = np.array([[S.fit(S.cloud_cells2(n, nboot=25, clip=CLIP, cache="sf4ms", sel=sel, pm=(px + ox, py + oy)), "dx", 15.0, 0.3)["chi2"] for oy in G] for ox in G])
            i, j = np.unravel_index(np.argmin(C), C.shape)
            near = C[np.abs(G)[:, None].repeat(len(G), 1) ** 2 + np.abs(G)[None, :] ** 2 <= 25 + 1e-9]
            r = {"sig_profile": ch, "sig_best": SIG[int(np.argmin(ch))], "dchi_sig": float(ch[0] - min(ch)),
                 "pm_best": [float(G[i]), float(G[j])], "chi2_pm_best": float(C[i, j]), "chi2_pm_within5": float(near.min()), "chi2_0": float(C[4, 4])}
            res[f"{n}:{lab}"] = r
            print(f"{n:10s} {lab:18s} χ²(σ=0) {ch[0]:.1f}: σ {r['sig_best']} сд/год даёт {min(ch):.1f}; сдвиг движения ≤5 сд/год даёт {r['chi2_pm_within5']:.1f}, лучший сдвиг ({G[i]:+.0f},{G[j]:+.0f}) → {C[i, j]:.1f}", flush=True)
    json.dump(res, open(S.OUT / "sf_cha.json", "w"), indent=1)
