"""Продолжение ism_sf_side.py (часть 23 REPORT.md).
1) Нуль-тест: деление звёзд Змееносца и Волка пополам по 12 направлениям (через 30°); для каждой пары половин —
   Δχ² = χ²(σ=0) − min χ²(σ) у каждой половины. Насколько необычна разница половин в направлении ассоциации.
2) Собственное движение пыли по половинам: сетка сдвигов движения облака ±15 сд/год (шаг 2,5) при σ = 0;
   лучшее движение и χ² для каждой половины — не требует ли каждая половина своего движения пыли.
Выход: sf_side2.json."""
import json
import pathlib
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_sf_side import ASSOC  # noqa: E402

SIG = [0, 10, 20, 30, 40, 60]


def sel_dir(theta, upper):
    def f(s, a, b):
        c = SkyCoord(s["ra"][a] * u.deg, s["dec"][a] * u.deg).galactic
        l, bb = c.l.wrap_at(180 * u.deg).deg, c.b.deg
        l0, b0 = np.median(l), np.median(bb)
        proj = (l - l0) * np.cos(np.radians(b0)) * np.cos(theta) + (bb - b0) * np.sin(theta)
        med = np.median(proj)
        return proj > med if upper else proj <= med
    return f


def dchi(n, sel, pm=None):
    c = []
    for sg in SIG:
        rows = S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", sig_pm=sg, sel=sel, pm=pm)
        c.append(S.fit(rows, "dx", 15.0, 0.3)["chi2"])
    return c[0] - min(c), SIG[int(np.argmin(c))]


if __name__ == "__main__":
    res = {}
    for n in ASSOC:
        la, ba = ASSOC[n]
        la = la - 360 if la > 180 else la
        s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
        c = SkyCoord(s["ra"][a] * u.deg, s["dec"][a] * u.deg).galactic
        l0, b0 = np.median(c.l.wrap_at(180 * u.deg).deg), np.median(c.b.deg)
        th_a = np.arctan2(ba - b0, (la - l0) * np.cos(np.radians(b0)))
        null = []
        for k in range(12):
            th = k * np.pi / 6
            d_up, s_up = dchi(n, sel_dir(th, True))
            d_lo, s_lo = dchi(n, sel_dir(th, False))
            null.append({"theta_deg": float(np.degrees(th)), "dchi_up": d_up, "dchi_lo": d_lo, "sig_up": s_up, "sig_lo": s_lo})
            print(f"{n} θ {np.degrees(th):5.0f}°: половина «по θ» Δχ² {d_up:5.1f} (σ {s_up}), «против θ» {d_lo:5.1f} (σ {s_lo})", flush=True)
        (px, py), dc = S.CLOUD[n]
        grid = {}
        for up in (True, False):
            th = th_a
            best = None
            for ox in np.arange(-15, 15.1, 2.5):
                for oy in np.arange(-15, 15.1, 2.5):
                    rows = S.cloud_cells2(n, nboot=30, clip=1e9, cache="sf4ms", sel=sel_dir(th, up), pm=(px + ox, py + oy))
                    ch = S.fit(rows, "dx", 15.0, 0.3)["chi2"]
                    if best is None or ch < best[2]:
                        best = (float(ox), float(oy), float(ch))
            rows = S.cloud_cells2(n, nboot=30, clip=1e9, cache="sf4ms", sel=sel_dir(th, up))
            ch0 = S.fit(rows, "dx", 15.0, 0.3)["chi2"]
            lab = "к ассоциации" if up else "от ассоциации"
            grid[lab] = {"best_offset": best[:2], "chi2_best": best[2], "chi2_0": ch0}
            print(f"{n} {lab}: лучший сдвиг движения пыли ({best[0]:+.1f}, {best[1]:+.1f}) сд/год, χ² {ch0:.1f} → {best[2]:.1f}", flush=True)
        res[n] = {"theta_assoc_deg": float(np.degrees(th_a)), "null": null, "pm_grid": grid}
    json.dump(res, open(S.OUT / "sf_side2.json", "w"), indent=1)
