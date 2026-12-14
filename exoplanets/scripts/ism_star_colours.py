"""Цвет собственной переменности звёзд по реальным данным Gaia — вместо грубого чёрного тела.

Пыль меняет блеск как ΔBP : ΔG : ΔRP ≈ 1,34 : 1 : 0,75. Звезда может менять блеск сама: нагреваться и остывать
(пульсации) или поворачиваться пятнами. Какой цвет у таких изменений в полосах Gaia?

1. Внутренние цвета BP−G и G−RP как функции Teff — по звёздам контрольного поля без пыли (b = −74°, E < 0,03):
   средние BP, G, RP из эпохальной фотометрии DR4, Teff из GSP-Phot, медианы в узких бинах Teff и гладкий полином.
2. Болометрическая поправка BC_G(Teff) — Andrae et al. 2018 (A&A 616, A8, табл. 8).
3. При постоянном радиусе m_X(T) = −10 log10 T − BC_X(T) + const, где BC_BP = BC_G − (BP−G), BC_RP = BC_G + (G−RP).
   - нагрев/остывание: ΔX/ΔG = (dm_X/dT)/(dm_G/dT);
   - пятна температуры κT на доле поверхности f: Δm_X ∝ 1 − 10^(−0,4 (m_X(κT) − m_X(T))); κ = 0,7, 0,8, 0,9
     (холодные пятна) и 1,1 (факелы).
4. Векторы считаются для каждой звезды за облаком из пар цветового анализа (её Teff) и берётся медиана.
   Сравнение с измеренным цветом избытка (chroma.json) по χ² с полной ковариацией.

Запуск: <python с numpy/pandas> scripts/ism_star_colours.py
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_chroma import FIELDS, dust_vector, pairs  # noqa: E402
from ism_colour_trends import CACHE, OUT, load_joined  # noqa: E402

BC_HOT = (6.000e-02, 6.731e-05, -6.647e-08, 2.859e-11, -7.197e-15)   # 4000–8000 K
BC_COOL = (1.749e+00, 1.977e-03, 3.737e-07, -8.966e-11, -4.183e-14)  # 3300–4000 K
T_RANGE = (3400.0, 7800.0)


def bc_g(T):
    T = np.asarray(T, float)
    x = T - 5772.0
    a = np.where(T >= 4000.0, 1.0, 0.0)
    hot = sum(c * x ** i for i, c in enumerate(BC_HOT))
    cool = sum(c * x ** i for i, c in enumerate(BC_COOL))
    return a * hot + (1 - a) * cool


def colour_relations(name="ctrl_hilat"):
    """BP−G, G−RP и Teff как функции наблюдаемого BP−RP по звёздам контрольного поля (b = −74°: пыли там
    E(B−V) ~ 0,01–0,02, поэтому наблюдаемые цвета ≈ собственные). Бины по цвету (он точнее Teff),
    в каждом — медианы; Teff(цвет) делаем монотонным."""
    import pandas as pd
    ep = np.load(CACHE / f"{name}_epoch.npz")
    df = pd.DataFrame({"sid": ep["source_id"], "g": ep["g_mag"], "bp": ep["bp_mag"], "rp": ep["rp_mag"]})
    med = df.groupby("sid").median()
    s, _ = load_joined(name)
    k = np.clip(np.searchsorted(med.index.values, s["source_id"]), 0, len(med) - 1)
    ok = (med.index.values[k] == s["source_id"]) & np.isfinite(s["teff"]) & (s["var"] != "VARIABLE")
    bp, g, rp = (med[c].values[k][ok] for c in ("bp", "g", "rp"))
    C, T = bp - rp, s["teff"][ok].astype(float)
    good = np.isfinite(C) & np.isfinite(bp - g) & np.isfinite(g - rp)
    C, T, bg, gr = C[good], T[good], (bp - g)[good], (g - rp)[good]
    edges = np.arange(0.40, 3.01, 0.05)
    out = {"C": [], "T": [], "bp_g": [], "g_rp": [], "n": []}
    for c0, c1 in zip(edges[:-1], edges[1:]):
        m = (C >= c0) & (C < c1)
        if m.sum() >= 30:
            out["C"].append(float(np.median(C[m])))
            out["T"].append(float(np.median(T[m])))
            out["bp_g"].append(float(np.median(bg[m])))
            out["g_rp"].append(float(np.median(gr[m])))
            out["n"].append(int(m.sum()))
    out["T"] = np.minimum.accumulate(out["T"]).tolist()  # Teff убывает с цветом
    out["n_stars"] = int(len(C))
    return out


def _interp(rel):
    from scipy.interpolate import PchipInterpolator
    # уникальные узлы по log T (по возрастанию)
    lt = np.log10(np.array(rel["T"]))[::-1]
    keep = np.r_[True, np.diff(lt) > 1e-4]
    f = {k: PchipInterpolator(lt[keep], np.array(rel[k])[::-1][keep], extrapolate=False) for k in ("bp_g", "g_rp")}
    return f, (10 ** lt[keep][0], 10 ** lt[keep][-1])


def mags(T, rel):
    """m_BP, m_G, m_RP при постоянном радиусе (с точностью до общей константы); вне покрытых Teff — nan."""
    f, _ = _interp(rel)
    T = np.asarray(T, float)
    lt = np.log10(T)
    g = -10.0 * lt - bc_g(T)
    return g + f["bp_g"](lt), g, g - f["g_rp"](lt)


def temp_vector(T, rel, h=10.0):
    a, b = mags(T + h, rel), mags(T - h, rel)
    d = [p - q for p, q in zip(a, b)]
    return d[0] / d[1], d[2] / d[1]


def spot_vector(T, rel, kappa):
    m0, ms = mags(T, rel), mags(kappa * T, rel)
    d = [1.0 - 10 ** (-0.4 * (q - p)) for p, q in zip(m0, ms)]
    return d[0] / d[1], d[2] / d[1]


def chi2(m, C, v):
    d = np.asarray(m) - np.asarray(v)
    return float(d @ np.linalg.inv(np.asarray(C)) @ d)


if __name__ == "__main__":
    rel = colour_relations()
    print(f"colour relations from {rel['n_stars']} stars of the dust-free field", flush=True)
    for c, t, a, b in list(zip(rel["C"], rel["T"], rel["bp_g"], rel["g_rp"]))[::5]:
        print(f"  BP-RP {c:.2f}: Teff {t:.0f}  BP-G {a:.3f}  G-RP {b:.3f}")
    ch = json.load(open(OUT / "chroma.json"))
    comb = ch["combined"]
    teffs, bprp, E = [], [], []
    for name in comb["clouds"]:
        s, V, a, b = pairs(name, *FIELDS[name])
        teffs.append(s["teff"][a])
        bprp.append(s["bp_rp"][a])
        E.append(s["ebpminrp"][a])
    T = np.concatenate(teffs)
    T = T[np.isfinite(T)].astype(float)
    lo_T, hi_T = _interp(rel)[1]
    print(f"Teff covered by the colour relations: {lo_T:.0f}-{hi_T:.0f} K; stars behind clouds inside: "
          f"{np.mean((T > lo_T + 20) & (T < hi_T - 20)):.0%}")
    models = {"dust (Gaia extinction law)": np.median(np.array(dust_vector(np.concatenate(bprp), np.concatenate(E))), axis=1),
              "heating/cooling (Gaia colours)": np.nanmedian(np.array(temp_vector(T, rel)), axis=1)}
    for kappa in (0.7, 0.8, 0.9, 1.1):
        models[f"spots kappa={kappa}"] = np.nanmedian(np.array(spot_vector(T, rel, kappa)), axis=1)
    models["grey"] = np.array([1.0, 1.0])
    m = (comb["bp_g"], comb["rp_g"])
    res = {"teff_median": float(np.median(T)), "teff_iqr": [float(q) for q in np.percentile(T, [25, 75])],
           "measured": m, "cov": comb["cov"], "relations": rel, "models": {}}
    print(f"Teff of stars behind clouds: median {np.median(T):.0f} K, IQR {np.percentile(T, 25):.0f}-{np.percentile(T, 75):.0f}")
    print(f"measured excess: BP/G {m[0]:.3f}  RP/G {m[1]:.3f}")
    for k, v in models.items():
        c = chi2(m, comb["cov"], v)
        res["models"][k] = {"bp_g": float(v[0]), "rp_g": float(v[1]), "chi2": c}
        print(f"  {k:32s} BP/G {v[0]:.3f}  RP/G {v[1]:.3f}  chi2 {c:6.1f}")
    json.dump(res, open(OUT / "star_colours.json", "w"), indent=1)
