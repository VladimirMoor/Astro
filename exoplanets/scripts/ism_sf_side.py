"""Сторона облака, обращённая к Скорпиону–Центавру (часть 23 REPORT.md). Проверка гипотезы «пыль перестраивается
под ветрами ассоциации»: составляющая, растущая только со временем (σ модели части 21), должна быть сильнее на стороне
облака, обращённой к центру ассоциации. Центры (галактические l, b): Upper Sco (352, +20) для Змееносца,
UCL (320, +12) для Волка. Звёзды за облаком делятся пополам по проекции положения на направление «центр облака →
центр ассоциации». Для каждой половины — профиль χ² по σ (как в ism_sf_sigma.py). Выход: sf_side.json."""
import json
import pathlib
import sys

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

ASSOC = {"ophiuchus": (352.0, 20.0), "lupus": (320.0, 12.0)}
SIG = [0, 5, 10, 15, 20, 25, 30, 40, 60]


def sel_side(name, near):
    def f(s, a, b):
        c = SkyCoord(s["ra"][a] * u.deg, s["dec"][a] * u.deg).galactic
        l, bb = c.l.wrap_at(180 * u.deg).deg, c.b.deg
        l0, b0 = np.median(l), np.median(bb)
        la, ba = ASSOC[name]
        la = la - 360 if la > 180 else la
        dvec = np.array([(la - l0) * np.cos(np.radians(b0)), ba - b0])
        dvec /= np.hypot(*dvec)
        proj = (l - l0) * np.cos(np.radians(b0)) * dvec[0] + (bb - b0) * dvec[1]
        med = np.median(proj)
        return proj > med if near else proj <= med
    return f


if __name__ == "__main__":
    res = {}
    for n in ASSOC:
        for near in (True, False):
            lab = f"{n}_{'к ассоциации' if near else 'от ассоциации'}"
            prof = []
            for sg in SIG:
                rows = S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", sig_pm=sg, sel=sel_side(n, near))
                f = S.fit(rows, "dx", 15.0, 0.3)
                prof.append((sg, f["chi2"], f["dof"], f["slope"]))
            c = np.array([q[1] for q in prof])
            i = int(np.argmin(c))
            sc = max(c[i] / prof[i][2], 1)
            ok = (c - c[i]) / sc < 1
            kk = 4.74 * S.CLOUD[n][1] / 1000
            res[lab] = {"profile": prof, "sig_best": SIG[i], "sig_1s": [SIG[int(np.flatnonzero(ok).min())], SIG[int(np.flatnonzero(ok).max())]], "kms": kk}
            print(f"{lab:28s} σ {SIG[i]} сд/год ({SIG[i] * kk:.0f} км/с), 1σ {res[lab]['sig_1s']}; χ²(0) {c[0]:.1f} → {c[i]:.1f}", flush=True)
    json.dump(res, open(S.OUT / "sf_side.json", "w"), indent=1)
