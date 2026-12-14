"""Пыль по карте Edenhofer против покраснения самой звезды (GSP-Phot): что из них «знает» о трендах блеска?

Карта сглажена (пиксель ~0,23°, т.е. ~0,6 пк на 140 пк) и не видит мелких сгустков; GSP-Phot видит весь столб до
звезды, но с ошибками модели. Остаток R = E_Gaia − 1,45·E_карта — пыль, которой нет в карте (мелкие сгустки или
пыль дальше 1250 пк), плюс ошибки GSP-Phot. Ячейки по полю, G, Teff, log g; внутри ячейки (и бина третьего признака)
делим пополам и сравниваем дисперсии наклонов G (как в ism_distance.py). Только поля облаков, расстояние > 400 пк.

Запуск: <python> scripts/ism_eh_resid.py
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_colour_trends import CACHE, OUT  # noqa: E402
from ism_distance import cat, load, split_test  # noqa: E402
from ism_edenhofer import K_EBPRP  # noqa: E402

CLOUDS = ["ophiuchus", "taurus", "cra", "lupus", "chamaeleon", "perseus", "orionA"]
CLOUD = {"ophiuchus": ((-7.0, -25.5), 139), "taurus": ((7.0, -21.0), 140), "cra": ((4.3, -27.3), 152),
         "lupus": ((-15.0, -23.0), 155), "chamaeleon": ((-22.2, 0.3), 190), "perseus": ((6.0, -9.0), 300),
         "orionA": ((1.2, 0.3), 400), "ctrl_hilat": ((7.0, -21.0), 140)}


def with_map(name):
    import ism_colour_trends as ict
    d = load(name, 9.0)
    s, _ = ict.load_joined(name)
    z = np.load(CACHE / f"{name}_eh.npz")
    o = np.argsort(z["source_id"])
    # load() отбирает звёзд тем же порядком, что load_joined; восстановим source_id через ту же маску
    from ism_activity import mid_jitter  # noqa: F401
    g = 1e3 * ict.load_joined(name)[1]["g_slope"]
    ok = (np.isfinite(g) & (s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE") & (s["parallax_over_error"] > 5)
          & (s["dist"] > 400) & np.isfinite(s["teff"]) & np.isfinite(s["logg"]) & (s["ebpminrp"] < 9.0))
    sid = s["source_id"][ok]
    j = np.clip(np.searchsorted(z["source_id"][o], sid), 0, len(o) - 1)
    for k in ("e_cloud", "e_total", "e_beyond"):
        d["m_" + k] = K_EBPRP * z[k][o][j]
    d["resid"] = d["E"] - d["m_e_total"]
    (px, py), dc = CLOUD[name]
    T = float(np.median(ict.load_joined(name)[1]["span_yr"]))
    d["dx"] = np.hypot(s["pmra"][ok] - px, s["pmdec"][ok] - py) * 1e-3 * dc * T
    return d


if __name__ == "__main__":
    d = cat([with_map(n) for n in CLOUDS])
    out = {}

    def run(label, **kw):
        r = split_test(d, **kw)
        out[label] = r
        print(f"{label:62s} {r['diff']:+.4f} ± {r['err']:.4f}  (база {r['base']:.3f}, {100 * r['rel']:+.1f}%)  ячеек {r['cells']} звёзд {r['stars']}  "
              f"отношение {r['ratio_med']:.2f}", flush=True)
    m = np.isfinite(d["m_e_total"])
    print("корреляция E_Gaia и карты:", np.corrcoef(d["E"][m], d["m_e_total"][m])[0, 1].round(3),
          " доля пыли облака в карте (медиана):", np.nanmedian(d["m_e_cloud"][m] / np.maximum(d["m_e_total"][m], 1e-3)).round(3))
    run("больше − меньше пыли по карте (облако), при том же E_Gaia", split="m_e_cloud", extra=(("E", 0.05),), mask=m.copy())
    run("больше − меньше E_Gaia, при той же пыли по карте", split="E", extra=(("m_e_total", 0.05),), mask=m.copy())
    run("больше − меньше остатка R, при той же пыли по карте", split="resid", extra=(("m_e_total", 0.05),), mask=m.copy())
    run("больше − меньше пыли за облаком (карта), при той же пыли облака", split="m_e_beyond", extra=(("m_e_cloud", 0.05),), mask=m.copy())
    # остаток R по третям Δx (движение облака): растёт ли его вклад со сдвигом луча, как у пыли?
    q = np.nanquantile(d["dx"], [0, 1 / 3, 2 / 3, 1])
    for k in range(3):
        mk = m & (d["dx"] >= q[k]) & (d["dx"] <= q[k + 1])
        run(f"остаток R, Δx {q[k]:.0f}–{q[k + 1]:.0f} а.е.", split="resid", extra=(("m_e_total", 0.05),), mask=mk)
    for k in range(3):
        mk = m & (d["dx"] >= q[k]) & (d["dx"] <= q[k + 1])
        run(f"пыль по карте при том же E_Gaia, Δx {q[k]:.0f}–{q[k + 1]:.0f} а.е.", split="m_e_cloud", extra=(("E", 0.05),), mask=mk)
    # поле без пыли: если «лишнее» E_Gaia само по себе даёт тренды (ошибки GSP-Phot у проблемных звёзд), оно проявится и тут
    c = with_map("ctrl_hilat")
    r = split_test(c, split="E", extra=(("m_e_total", 0.05),))
    out["ctrl: больше − меньше E_Gaia"] = r
    print(f"{'поле без пыли: больше − меньше E_Gaia при той же карте':62s} {r['diff']:+.4f} ± {r['err']:.4f}  (база {r['base']:.3f}, "
          f"{100 * r['rel']:+.1f}%)  звёзд {r['stars']}  отношение {r['ratio_med']:.2f}  E_Gaia медиана {np.median(c['E']):.3f}")
    json.dump(out, open(OUT / "eh_resid.json", "w"), indent=1)
