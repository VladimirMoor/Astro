"""Что такое остаток R = E(BP−RP) GSP-Phot − 1,45·E по карте Edenhofer? (REPORT.md, девятая часть)

При той же пыли по карте звёзды с большим R трендят на ~30% сильнее, но этот вклад не растёт со сдвигом луча Δx.
Две гипотезы:
  (П) пыль: плотные сгустки меньше пикселя карты (или пыль дальше 1250 пк);
  (О) ошибка GSP-Phot: E и Teff вырождены вдоль вектора покраснения; у «проблемных» звёзд (двойные, блендинг)
      E завышено, и такие звёзды сами трендят.
Проверки (ячейки, разности половин — как в ism_distance.py):
  A. ячейки по наблюдаемому BP−RP и пыли по карте вместо Teff, log g: если R — шум подгонки одинаковых звёзд, эффекта нет;
  B. чистые звёзды (RUWE < 1,1, ipd = 0, расстояние GSP-Phot согласуется с параллаксом в пределах 20%);
  C. по расстоянию звезды: пыль дальше 1250 пк карта не видит;
  D. качество астрометрии и Teff у половин с большим и малым R;
  E. цвет избыточной переменности: ΔBP/ΔG и ΔRP/ΔG у половин с большим R против малого (пыль 1,33 / 0,75, серое 1 / 1).
Запуск: <python> scripts/ism_resid_r.py
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_colour_trends import CACHE, OUT, load_joined, robust_sd  # noqa: E402
from ism_edenhofer import K_EBPRP  # noqa: E402

CLOUD = {"ophiuchus": ((-7.0, -25.5), 139), "taurus": ((7.0, -21.0), 140), "cra": ((4.3, -27.3), 152),
         "lupus": ((-15.0, -23.0), 155), "chamaeleon": ((-22.2, 0.3), 190), "perseus": ((6.0, -9.0), 300),
         "orionA": ((1.2, 0.3), 400), "ctrl_hilat": ((7.0, -21.0), 140)}


def load(name):
    s, tr = load_joined(name)
    t3 = dict(np.load(CACHE / f"{name}_trends3.npz"))
    o = np.argsort(t3["source_id"])
    j = np.clip(np.searchsorted(t3["source_id"][o], s["source_id"]), 0, len(o) - 1)
    has = t3["source_id"][o][j] == s["source_id"]
    z = np.load(CACHE / f"{name}_eh.npz")
    oz = np.argsort(z["source_id"])
    jz = np.clip(np.searchsorted(z["source_id"][oz], s["source_id"]), 0, len(oz) - 1)
    hz = z["source_id"][oz][jz] == s["source_id"]
    V = {b: np.where(has, 1e3 * t3[f"{b}_slope"][o][j], np.nan) for b in ("bp", "g", "rp")}
    (px, py), dc = CLOUD[name]
    T = float(np.median(tr["span_yr"]))
    d = {"G": s["phot_g_mean_mag"], "bprp": s["bp_rp"], "teff": s["teff"], "logg": s["logg"], "E": s["ebpminrp"],
         "Em": np.where(hz, K_EBPRP * z["e_total"][oz][jz], np.nan), "dist": s["dist"],
         "dg": s["distance_gspphot"] / s["dist"], "ruwe": s["ruwe"], "ipd": s["ipd_frac_multi_peak"],
         "bp": V["bp"], "g": V["g"], "rp": V["rp"],
         "dx": np.hypot(s["pmra"] - px, s["pmdec"] - py) * 1e-3 * dc * T}
    d["R"] = d["E"] - d["Em"]
    ok = (np.isfinite(d["g"]) & np.isfinite(d["bp"]) & np.isfinite(d["rp"]) & (s["ipd_frac_multi_peak"] < 5)
          & (s["var"] != "VARIABLE") & (s["parallax_over_error"] > 5) & (s["dist"] > 400) & np.isfinite(d["teff"])
          & np.isfinite(d["logg"]) & np.isfinite(d["Em"]) & np.isfinite(d["bprp"]))
    d = {k: v[ok] for k, v in d.items()}
    d["field"] = np.full(ok.sum(), list(CLOUD).index(name))
    return d


def cat(ds):
    return {k: np.concatenate([x[k] for x in ds]) for k in ds[0]}


def cells_split(d, keys, split, mask, nboot=300, seed=7, min_n=30):
    """В ячейках keys делим по split пополам. Возвращает разности var(G), cov(BP,G), cov(RP,G) «больше − меньше»
    (взвешенно по числу звёзд), их бутстреп по ячейкам и медианы признаков в половинах."""
    m = mask.copy()
    for b in ("g", "bp", "rp"):
        m &= np.abs(d[b]) < 8 * robust_sd(d[b][m])
    key = np.zeros(len(m))
    for k, w in keys:
        kk = np.floor(d[k] / w) if k != "field" else d[k]
        key = key * 10000 + (kk - np.nanmin(kk[m]))
    rows = []
    halves = {"hi": [], "lo": []}
    for k in np.unique(key[m]):
        c = np.flatnonzero(m & (key == k) & np.isfinite(d[split]))
        if len(c) < min_n:
            continue
        md = np.median(d[split][c])
        hi, lo = c[d[split][c] > md], c[d[split][c] <= md]
        if len(hi) < 10 or len(lo) < 10:
            continue

        def st(ix):
            g, bp, rp = d["g"][ix], d["bp"][ix], d["rp"][ix]
            return np.array([np.var(g, ddof=1), np.cov(bp, g)[0, 1], np.cov(rp, g)[0, 1]])
        rows.append(np.r_[st(hi) - st(lo), np.var(d["g"][lo], ddof=1), len(c)])
        halves["hi"].append(hi)
        halves["lo"].append(lo)
    r = np.array(rows)
    w = r[:, -1]

    def summ(rr, ww):
        a = np.average(rr[:, :3], axis=0, weights=ww)
        return a, a[1] / a[0], a[2] / a[0]
    a, bg, rg = summ(r, w)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(nboot):
        j = rng.integers(0, len(r), len(r))
        bs.append(np.r_[summ(r[j], w[j])[0], summ(r[j], w[j])[1:]])
    bs = np.array(bs)
    H, L = np.concatenate(halves["hi"]), np.concatenate(halves["lo"])
    med = {q: [float(np.nanmedian(d[q][H])), float(np.nanmedian(d[q][L]))] for q in ("R", "E", "Em", "teff", "bprp", "ruwe", "ipd", "dg", "dist", "dx")}
    med["dg_bad_frac"] = [float(np.mean(np.abs(d["dg"][H] - 1) > 0.2)), float(np.mean(np.abs(d["dg"][L] - 1) > 0.2))]
    return {"dvar": float(a[0]), "dvar_err": float(bs[:, 0].std()), "base": float(np.average(r[:, 3], weights=w)),
            "bp_g": float(bg), "bp_g_err": float(np.std(bs[:, 3])), "rp_g": float(rg), "rp_g_err": float(np.std(bs[:, 4])),
            "cells": int(len(r)), "stars": int(w.sum()), "medians_hi_lo": med}


if __name__ == "__main__" and not sys.argv[1:]:
    clouds = [n for n in CLOUD if n != "ctrl_hilat"]
    d = cat([load(n) for n in clouds])
    c = load("ctrl_hilat")
    out = {}
    K_TEFF = (("field", 1), ("G", 0.25), ("teff", 200.0), ("logg", 0.3), ("Em", 0.05))
    K_COL = (("field", 1), ("G", 0.25), ("bprp", 0.05), ("Em", 0.05))
    clean = (d["ruwe"] < 1.1) & (d["ipd"] == 0) & (np.abs(d["dg"] - 1) < 0.2)
    all_ = np.ones(len(d["g"]), bool)

    def run(label, dd, keys, mask, split="R"):
        r = cells_split(dd, keys, split, mask)
        out[label] = r
        mh = r["medians_hi_lo"]
        print(f"{label:52s} Δvar {r['dvar']:+.4f}±{r['dvar_err']:.4f} ({100 * r['dvar'] / r['base']:+.0f}%)  "
              f"BP/G {r['bp_g']:.2f}±{r['bp_g_err']:.2f} RP/G {r['rp_g']:.2f}±{r['rp_g_err']:.2f}  звёзд {r['stars']}  | "
              f"R {mh['R'][0]:+.3f}/{mh['R'][1]:+.3f} Teff {mh['teff'][0]:.0f}/{mh['teff'][1]:.0f} RUWE {mh['ruwe'][0]:.3f}/{mh['ruwe'][1]:.3f} "
              f"плохое d_GSP {mh['dg_bad_frac'][0]:.2f}/{mh['dg_bad_frac'][1]:.2f} d {mh['dist'][0]:.0f}/{mh['dist'][1]:.0f}", flush=True)

    run("облака: по R при тех же Teff, log g, карте", d, K_TEFF, all_)
    run("облака: по R при том же видимом BP−RP и карте", d, K_COL, all_)
    run("облака, чистые: по R при тех же Teff, log g, карте", d, K_TEFF, clean)
    run("облака, чистые: по R при том же BP−RP и карте", d, K_COL, clean)
    for d0, d1 in ((400, 1000), (1000, 1500), (1500, 1e5)):
        run(f"облака: по R, звёзды {d0}–{d1:.0f} пк", d, K_TEFF, (d["dist"] >= d0) & (d["dist"] < d1))
    run("облака: по самой карте при том же E_Gaia (для сравнения)", d,
        (("field", 1), ("G", 0.25), ("teff", 200.0), ("logg", 0.3), ("E", 0.05)), all_, split="Em")
    run("облака: по E_Gaia при той же карте — цвет", d, K_TEFF, all_, split="E")
    run("поле без пыли: по R при тех же Teff, log g, карте", c, K_TEFF, np.ones(len(c["g"]), bool))
    run("поле без пыли: по R при том же BP−RP и карте", c, K_COL, np.ones(len(c["g"]), bool))
    json.dump(out, open(OUT / "resid_r.json", "w"), indent=1)


def extra():
    """Зависимость вклада R от сдвига луча Δx и от пыли облака по карте; пишет resid_r_extra.json."""
    clouds = [n for n in CLOUD if n != "ctrl_hilat"]
    d = cat([load(n) for n in clouds])
    K_TEFF = (("field", 1), ("G", 0.25), ("teff", 200.0), ("logg", 0.3), ("Em", 0.05))
    out = {}
    q = np.quantile(d["dx"], [0, 0.25, 0.5, 0.75, 1])
    for k in range(4):
        m = (d["dx"] >= q[k]) & (d["dx"] <= q[k + 1])
        r = cells_split(d, K_TEFF, "R", m)
        dR = r["medians_hi_lo"]["R"][0] - r["medians_hi_lo"]["R"][1]
        out[f"dx {q[k]:.0f}-{q[k + 1]:.0f}"] = r
        print(f"Δx {q[k]:5.1f}–{q[k + 1]:5.1f} а.е.: Δvar {r['dvar']:+.4f}±{r['dvar_err']:.4f}  ΔR {dR:.3f}  на 0,1 R: {0.1 * r['dvar'] / dR:.3f}", flush=True)
    for e0, e1 in ((0, 0.15), (0.15, 0.35), (0.35, 0.6), (0.6, 5)):
        m = (d["Em"] >= e0) & (d["Em"] < e1)
        r = cells_split(d, K_TEFF, "R", m)
        dR = r["medians_hi_lo"]["R"][0] - r["medians_hi_lo"]["R"][1]
        out[f"Em {e0}-{e1}"] = r
        print(f"карта E {e0:.2f}–{e1:.2f}: Δvar {r['dvar']:+.4f}±{r['dvar_err']:.4f}  ΔR {dR:.3f}  на 0,1 R: {0.1 * r['dvar'] / dR:.3f}  "
              f"BP/G {r['bp_g']:.2f}±{r['bp_g_err']:.2f} RP/G {r['rp_g']:.2f}±{r['rp_g_err']:.2f}", flush=True)
    json.dump(out, open(OUT / "resid_r_extra.json", "w"), indent=1)


if __name__ == "__main__" and sys.argv[1:] == ["extra"]:
    extra()
