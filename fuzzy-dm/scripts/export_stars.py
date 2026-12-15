"""Массивы отдельных звёзд для подгонки Джинса: PM (Gaia DR4) и лучевые скорости, с моделью ошибок и поля.

Повторяет отбор measure_pm.py / measure_los.py (детерминированный) и берёт из их JSON масштаб ошибок f(G), eps
и долю членов в кольцах. Результат: results/stars/<галактика>.npz
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import measure_los as L  # noqa: E402
import measure_pm as M  # noqa: E402
from galaxies import GAL  # noqa: E402


def frac_at(R, annuli):
    """Доля членов у звезды: значение кольца, в которое она попадает."""
    f = np.zeros(len(R))
    for a in annuli:
        m = (R >= a["R_lo"]) & (R < a["R_hi"])
        f[m] = a["f"][0]
    return np.clip(f, 0.01, 0.999)


# принятая модель ошибок PM: постоянный свободный масштаб f и доля eps (как del Pino+2026); у Draco данных мало
# и eps вырождается с дисперсией, поэтому калибровка DR4 по квазарам фиксирована (у del Pino+ f=0.989, eps=0.005)
PM_VARIANT = {"Fornax": "_const", "Sculptor": "_const", "UrsaMinor": "_const", "Draco": "_fixed"}


def pm_stars(name, k_err=1.057, s0=0.0043, variant=None):
    variant = PM_VARIANT[name] if variant is None else variant
    js = json.loads((ROOT / "results" / "pm" / f"{name}{variant}.json").read_text())
    g, s, geo, C = M.load(name, k_err, s0)
    pm0 = np.array(js["pm0"])
    pa, pd = M.perspective(geo, pm0, M.VLOS[name], g["D"])
    dpm = np.c_[s["pmra"], s["pmdec"]] - np.c_[pa, pd]
    cm = M.cmd_mask(s, geo, g, dpm)
    use = cm & (geo["rad"] < 0.8 * g["r_sel"])
    sub = {k: v[use] for k, v in geo.items() if k in ("uE", "uN")}
    x = M.to_RT(dpm[use], sub)
    Cx = M.cov_RT(C[use], sub)
    lf = M.field_density(x, Cx, np.hypot(*x.T) > 0.5)
    G = s["phot_g_mean_mag"][use]
    lf0, f1, eps = js["global"].get("errp_median", (0.0, 0.0, 0.0))
    sc = np.exp(lf0) * (1 + f1 * (G - 19.0))
    R = geo["Rpc"][use]
    return dict(pm_variant=variant, pm_x=x, pm_C=Cx * (sc ** 2)[:, None, None], pm_lf=lf, pm_eps=np.full(len(x), eps), pm_R=R,
                pm_f=frac_at(R, js["annuli"]), pm_G=G)


def los_stars(name):
    js = json.loads((ROOT / "results" / "los" / f"{name}.json").read_text())
    g = GAL[name]
    ra, dec, v, e = L.load(name)
    pm = json.loads((ROOT / "results" / "pm" / f"{name}.json").read_text())["pm0"]
    geo = M.geometry({"ra": ra, "dec": dec}, g)
    V = M.VLOS[name] * geo["n0"] + M.K4 * g["D"] * (pm[0] * geo["e0"] + pm[1] * geo["N0"])
    vc = v - (geo["n"] @ V - M.VLOS[name])
    near = np.abs(vc - M.VLOS[name]) < 150
    vc, e, R = vc[near], e[near], geo["Rpc"][near]
    fg = L.field_fit(vc, e, M.VLOS[name])
    return dict(los_v=vc - js["global"]["v0"][0], los_e=e, los_lf=fg, los_R=R, los_f=frac_at(R, js["annuli"]))


if __name__ == "__main__":
    od = ROOT / "results" / "stars"
    od.mkdir(parents=True, exist_ok=True)
    for n in sys.argv[1:] or list(GAL):
        d = pm_stars(n)
        d.update(los_stars(n))
        np.savez(od / f"{n}.npz", **d)
        print(n, "PM stars", len(d["pm_R"]), "LOS stars", len(d["los_R"]))
