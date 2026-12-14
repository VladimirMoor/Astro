"""Почему у звёзд без пыли ближние (при тех же G, Teff, log g) имеют больший разброс долгих трендов блеска?

Это мешает подбору пар в анализе пыли (REPORT.md, шестая часть). Возможные причины:
  а) светимость и возраст: при том же видимом G и той же Teff ближняя звезда — менее яркая, ближе к главной
     последовательности, моложе и активнее;
  б) собственное движение: ближние звёзды движутся быстрее по небу, и меняется засветка от соседей
     (или луч сильнее смещается в близкой пыли);
  в) двойные: при том же физическом расстоянии между компонентами у ближних больше угловое — частично
     разрешённые пары дают сбои фотометрии.

Метод: звёзды без пыли (поле высоких широт и звёзды E < 0,3 в полях облаков) с теми же отборами, что в парах.
Ячейки по G (0,25), Teff (200 K), log g (0,3) и, где нужно, ещё по одному признаку. В ячейке делим звёзды
пополам по проверяемому признаку и берём разность дисперсий наклонов G (после отсечения 8σ).
Среднее по ячейкам с весом числа звёзд, ошибка — бутстреп по ячейкам.

Запуск: <python с numpy/scipy/pandas> scripts/ism_distance.py
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_colour_trends import OUT, load_joined, robust_sd  # noqa: E402

FIELDS = {"ctrl_hilat": 0.3, "ophiuchus": 0.3, "taurus": 0.3, "cra": 0.3, "lupus": 0.3, "chamaeleon": 0.3,
          "perseus": 0.3, "orionA": 0.3}


def load(name, e_max):
    from ism_activity import mid_jitter
    s, tr = load_joined(name)
    g = 1e3 * tr["g_slope"]
    ok = (np.isfinite(g) & (s["ipd_frac_multi_peak"] < 5) & (s["var"] != "VARIABLE") & (s["parallax_over_error"] > 5)
          & (s["dist"] > 400) & np.isfinite(s["teff"]) & np.isfinite(s["logg"]) & (s["ebpminrp"] < e_max))
    mid, mj = mid_jitter(name)
    k = np.clip(np.searchsorted(mid, s["source_id"]), 0, len(mid) - 1)
    jit = np.where(mid[k] == s["source_id"], mj[k], np.nan)
    d = {"g": g, "G": s["phot_g_mean_mag"], "teff": s["teff"], "logg": s["logg"], "dist": s["dist"],
         "pm": np.hypot(s["pmra"], s["pmdec"]), "ruwe": s["ruwe"], "ipd": s["ipd_frac_multi_peak"], "E": s["ebpminrp"],
         "jit": jit, "MG": s["phot_g_mean_mag"] + 5 * np.log10(s["parallax"] / 100.0)}
    d = {k: v[ok] for k, v in d.items()}
    d["field"] = np.full(ok.sum(), name)
    return d


def cat(ds):
    return {k: np.concatenate([d[k] for d in ds]) for k in ds[0]}


def split_test(d, split, extra=(), mask=None, nboot=300, seed=5, what="g", stat="var"):
    """В ячейках (поле, G, Teff, log g, extra) делим по split пополам; возвращает разность «больше − меньше»."""
    m = np.ones(len(d["g"]), bool) if mask is None else mask
    lim = 8 * robust_sd(d["g"][m])
    m &= np.abs(d["g"]) < lim
    keys = [np.unique(d["field"], return_inverse=True)[1], np.floor(d["G"] / 0.25), np.floor(d["teff"] / 200), np.floor(d["logg"] / 0.3)]
    for name, w in extra:
        keys.append(np.floor(d[name] / w))
    key = np.zeros(len(d["g"]))
    for kk in keys:
        key = key * 1000 + (kk - np.nanmin(kk))
    rows = []
    for k in np.unique(key[m]):
        c = m & (key == k) & np.isfinite(d[split]) & np.isfinite(d[what])
        if c.sum() < 30:
            continue
        x, v = d[split][c], d[what][c]
        md = np.median(x)
        hi, lo = v[x > md], v[x <= md]
        if len(hi) < 10 or len(lo) < 10:
            continue
        f = (lambda a: np.var(a, ddof=1)) if stat == "var" else np.median
        rows.append((f(hi) - f(lo), f(lo), c.sum(), np.median(x[x > md]) / np.median(x[x <= md])))
    r = np.array(rows)
    w = r[:, 2]
    mean = np.average(r[:, 0], weights=w)
    base = np.average(r[:, 1], weights=w)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(nboot):
        j = rng.integers(0, len(r), len(r))
        bs.append(np.average(r[j, 0], weights=w[j]))
    return {"diff": float(mean), "err": float(np.std(bs)), "base": float(base), "rel": float(mean / base),
            "cells": int(len(r)), "stars": int(w.sum()), "ratio_med": float(np.median(r[:, 3]))}


if __name__ == "__main__":
    ds = [load(n, e) for n, e in FIELDS.items()]
    d = cat(ds)
    d["inv_dist"] = -d["dist"]  # «больше» = ближе
    d["logdist"] = np.log10(d["dist"])
    clean = (d["ruwe"] < 1.1) & (d["ipd"] == 0)
    out = {}

    def run(label, **kw):
        r = split_test(d, **kw)
        out[label] = r
        print(f"{label:58s} {r['diff']:+.4f} ± {r['err']:.4f}  (база {r['base']:.3f}, {100 * r['rel']:+.1f}%)  "
              f"ячеек {r['cells']} звёзд {r['stars']} отношение {r['ratio_med']:.2f}", flush=True)

    run("ближе − дальше: все", split="inv_dist")
    run("ближе − дальше: только поле без пыли", split="inv_dist", mask=d["field"] == "ctrl_hilat")
    run("ближе − дальше: поля облаков (E<0,3)", split="inv_dist", mask=d["field"] != "ctrl_hilat")
    run("ближе − дальше: RUWE<1,1 и ipd=0", split="inv_dist", mask=clean.copy())
    run("ближе − дальше: при том же pm (бины 2 мсд/год)", split="inv_dist", extra=(("pm", 2.0),))
    run("быстрее − медленнее pm: при том же расстоянии (0,1 dex)", split="pm", extra=(("logdist", 0.1),))
    run("быстрее − медленнее pm: все", split="pm")
    run("больше − меньше RUWE: при том же расстоянии", split="ruwe", extra=(("logdist", 0.1),))
    run("больше − меньше E: при том же расстоянии", split="E", extra=(("logdist", 0.1),))
    run("ближе − дальше: при той же дрожи (0,5 ммаг)", split="inv_dist", extra=(("jit", 0.5),))
    run("дрожь, медиана: ближе − дальше", split="inv_dist", what="jit", stat="median")
    run("RUWE, медиана: ближе − дальше", split="inv_dist", what="ruwe", stat="median")
    run("E, медиана: ближе − дальше", split="inv_dist", what="E", stat="median")
    json.dump(out, open(OUT / "distance_effect.json", "w"), indent=1)
