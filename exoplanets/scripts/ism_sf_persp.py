"""Перспектива движения облака по полю (часть 24 REPORT.md). Облако в целом движется как его молодые звёзды
(S.CLOUD), но видимое собственное движение одной и той же пространственной скорости меняется по полю. Поправка:
μ(звезда) = μ_облака + [μ_отраж(положение звезды) − μ_отраж(центр поля)], где μ_отраж — отражённое движение Солнца
(11,1; 12,24; 7,25 км/с) для облака, покоящегося относительно LSR, на расстоянии облака. Для каждого облака —
χ² по Δx, по Δt, β, профиль σ и асимметрия половин (12 направлений) с поправкой и без. Выход: sf_persp.json."""
import json
import pathlib
import sys

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactic, ICRS, CartesianRepresentation

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
from ism_sf_side2 import sel_dir  # noqa: E402

VSUN_GAL = np.array([11.1, 12.24, 7.25])  # км/с, U V W в галактических осях
_v = SkyCoord(CartesianRepresentation(*VSUN_GAL, unit=u.km / u.s), frame=Galactic).icrs.cartesian.xyz.value  # направление в ICRS
VSUN_ICRS = _v / np.linalg.norm(_v) * np.linalg.norm(VSUN_GAL)


def reflex(ra, dec, d_pc):
    al, de = np.radians(ra), np.radians(dec)
    e = np.c_[-np.sin(al), np.cos(al), np.zeros_like(al)]
    n = np.c_[-np.sin(de) * np.cos(al), -np.sin(de) * np.sin(al), np.cos(de)]
    k = 4.74047 * d_pc / 1000
    return -(e @ VSUN_ICRS) / k, -(n @ VSUN_ICRS) / k


def persp(name):
    (px, py), dc = S.CLOUD[name]

    def f(s, a):
        ra, dec = s["ra"][a], s["dec"][a]
        rx, ry = reflex(ra, dec, dc)
        c = SkyCoord(ra * u.deg, dec * u.deg).cartesian.xyz.value.mean(1)
        c /= np.linalg.norm(c)
        ra0, de0 = np.degrees(np.arctan2(c[1], c[0])) % 360, np.degrees(np.arcsin(c[2]))
        r0x, r0y = reflex(np.array([ra0]), np.array([de0]), dc)
        return px + rx - r0x[0], py + ry - r0y[0]
    return f


SIG = [0, 10, 20, 30, 40, 60]


def summary(n, pm):
    rows = S.cloud_cells2(n, nboot=60, clip=1e9, cache="sf4ms", pm=pm)
    fx, ft = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3)
    ch = [S.fit(S.cloud_cells2(n, nboot=40, clip=1e9, cache="sf4ms", pm=pm, sig_pm=sg), "dx", 15.0, 0.3)["chi2"] for sg in SIG]
    asym = []
    for k in range(6):
        th = k * np.pi / 6
        d = []
        for up in (True, False):
            c = [S.fit(S.cloud_cells2(n, nboot=30, clip=1e9, cache="sf4ms", pm=pm, sig_pm=sg, sel=sel_dir(th, up)), "dx", 15.0, 0.3)["chi2"] for sg in (0, 20, 60)]
            d.append(c[0] - min(c))
        asym.append(abs(d[0] - d[1]))
    return {"chi2_dx": fx["chi2"], "dof": fx["dof"], "beta": fx["slope"], "chi2_dt": ft["chi2"], "sig_profile": ch,
            "sig_best": SIG[int(np.argmin(ch))], "dchi_sig": ch[0] - min(ch), "asym_max": max(asym)}


if __name__ == "__main__":
    res = {}
    for n in S.CLOUD:
        (px, py), dc = S.CLOUD[n]
        f = persp(n)
        s, V, a, b = S.pairs(n, *S.FIELDS[n], match=S.MATCH)
        qx, qy = f(s, a)
        r0, r1 = summary(n, None), summary(n, f)
        res[n] = {"no_persp": r0, "persp": r1, "pm_spread": [float(np.std(qx)), float(np.std(qy))]}
        print(f"{n:11s} разброс поправки {np.std(qx):.2f}/{np.std(qy):.2f} сд/год | без: χ²Δx {r0['chi2_dx']:.1f} β {r0['beta']:.2f}, σ {r0['sig_best']} (Δχ² {r0['dchi_sig']:.1f}), асимм. {r0['asym_max']:.1f} | "
              f"с перспективой: χ²Δx {r1['chi2_dx']:.1f} β {r1['beta']:.2f}, σ {r1['sig_best']} (Δχ² {r1['dchi_sig']:.1f}), асимм. {r1['asym_max']:.1f}", flush=True)
    json.dump(res, open(S.OUT / "sf_persp.json", "w"), indent=1)
