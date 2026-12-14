"""Пила после вычитания общей моды поля (часть 22 REPORT.md). Из каждой звезды вычитается медиана отклонений звёзд
того же наблюдаемого BP−RP (бины 0,1) в том же проходе Gaia (S.common_mode, как для кэша sf4). Ошибка калибровки,
зависящая от наблюдаемого цвета и общая для прохода, при этом уходит; пыль на отдельных лучах — нет.
Узкие окна интервалов из ism_sf_annual.py, линейная SF. Кэш <name>_annual_cm.npz; выход sf_annual_cm.json."""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_annual as AN  # noqa: E402

S.EDGES, S.NB = AN.EDGES_A, len(AN.EDGES_A) - 1


def compute(name):
    f = S.CACHE / f"{name}_annual_cm.npz"
    if f.exists():
        return
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep, mags, summ = S.common_mode(name, False)
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g = mags["g"][sel]
    sg = 1.0857 / ep["g_flux_over_error"][sel].astype(float)
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg) & (sg > 0)
    sid, t, g, sg = sid[ok], t[ok], g[ok], sg[ok]
    o = np.argsort(sid, kind="stable")
    sid, t, g, sg = sid[o], t[o], g[o], sg[o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, R = [], []
    for p, q in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        if q - p < 25:
            continue
        ra, dec = pos[int(sid[p])]
        R.append(S.star_sf2(t[p:q], g[p:q], sg[p:q], ra, dec, est="ms"))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R))
    print(name, "звёзд", len(ids), flush=True)


if __name__ == "__main__":
    fin = json.load(open(S.OUT / "sf_final.json"))["fit_dx_lag0.3"]
    beta = fin["slope"]
    res = {}
    O, E, M = [], [], []
    for n in S.CLOUD:
        compute(n)
        rows = [r for r in S.cloud_cells2(n, nboot=60, clip=1e9, cache="annual_cm") if r["bin"] in AN.WIN]
        res[n] = rows
        A = fin["A"][n]
        for g in range(3):
            ob = {r["bin"]: r for r in rows if r["group"] == g}
            m = lambda r: A * (r["dx"] / 15) ** (2 * beta)
            for mid, lo, hi in ((4, 2, 6), (8, 6, 10)):
                if all(k in ob for k in (mid, lo, hi)):
                    O.append(ob[mid]["D"] - (ob[lo]["D"] + ob[hi]["D"]) / 2)
                    E.append(np.sqrt(ob[mid]["D_err"] ** 2 + (ob[lo]["D_err"] ** 2 + ob[hi]["D_err"] ** 2) / 4))
                    M.append(m(ob[mid]) - (m(ob[lo]) + m(ob[hi])) / 2)
    O, E, M = map(np.array, (O, E, M))
    w = E ** -2
    sw = [float((w * O).sum() / w.sum()), float(w.sum() ** -0.5), float((w * M).sum() / w.sum())]
    print(f"после вычитания общей моды: пила {sw[0]:+.2f} ± {sw[1]:.2f} ммаг² (модель {sw[2]:+.2f})", flush=True)
    W = [0, 0.5, 1, 1.5, 2, 3]
    prof = []
    for wv in W:
        rows = []
        for n in S.CLOUD:
            rows += [r for r in S.cloud_cells2(n, nboot=40, clip=1e9, cache="annual_cm", plx_w=wv) if r["bin"] in AN.WIN]
        f = S.fit(rows, "dx", 15.0, 0.3)
        prof.append({"w": wv, "chi2": f["chi2"], "dof": f["dof"], "beta": f["slope"]})
    print("χ² по весу параллакса: " + ", ".join(f"{p['w']}: {p['chi2']:.1f}" for p in prof), flush=True)
    json.dump({"saw": sw, "plx_profile": prof, "cells": res}, open(S.OUT / "sf_annual_cm.json", "w"), indent=1)
