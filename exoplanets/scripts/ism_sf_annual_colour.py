"""Цвет «полугодовой пилы» (часть 22 REPORT.md). Те же узкие окна интервалов, что в ism_sf_annual.py, но по трём
полосам (star_sf3, линейные ковариации): Var(ΔG), Cov(ΔBP,ΔG), Cov(ΔRP,ΔG). Для пыли отношения Cov/Var = 1,33 и 0,75
(как у всего избытка, часть 7). Пила = окно полугода − среднее соседних целых лет, по всем облакам и третям скорости;
отношения пилы сравниваются с отношениями всего избытка на тех же окнах. Кэш <name>_annual3.npz; выход sf_annual_colour3.json."""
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
    f = S.CACHE / f"{name}_annual3.npz"
    if f.exists():
        return
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep = np.load(S.CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g, bp, rp = (ep[k][sel].astype(float) for k in ("g_mag", "bp_mag", "rp_mag"))
    sg = 1.0857 / ep["g_flux_over_error"][sel].astype(float)
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg) & (sg > 0)
    sid, t, g, bp, rp, sg = sid[ok], t[ok], g[ok], bp[ok], rp[ok], sg[ok]
    o = np.argsort(sid, kind="stable")
    sid, t, g, bp, rp, sg = sid[o], t[o], g[o], bp[o], rp[o], sg[o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, R = [], []
    for p, q in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        if q - p < 25:
            continue
        ra, dec = pos[int(sid[p])]
        R.append(S.star_sf3(t[p:q], g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec, est="ms"))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R))
    print(name, "звёзд", len(ids), flush=True)


if __name__ == "__main__":
    for n in S.CLOUD:
        compute(n)
    saws, tots = [], []
    for n in S.CLOUD:
        rows = S.colour_cells(n, nboot=100, clip=1e9, cache="annual3")
        for g in range(3):
            ob = {r["bin"]: r for r in rows if r["group"] == g}
            for mid, lo, hi in ((4, 2, 6), (8, 6, 10)):
                if all(k in ob for k in (mid, lo, hi)):
                    v = np.array(ob[mid]["D"]) - (np.array(ob[lo]["D"]) + np.array(ob[hi]["D"])) / 2
                    C = np.array(ob[mid]["cov"]) + (np.array(ob[lo]["cov"]) + np.array(ob[hi]["cov"])) / 4
                    saws.append((v, C))
            for k in AN.WIN:
                if k in ob:
                    tots.append((np.array(ob[k]["D"]), np.array(ob[k]["cov"])))

    def combine(lst):
        # общий взвешенный по обратной ковариации вектор (G, BP·G, RP·G, BP·RP)
        Wsum = np.zeros((4, 4))
        b = np.zeros(4)
        for v, C in lst:
            W = np.linalg.inv(C + 1e-9 * np.eye(4))
            Wsum += W
            b += W @ v
        cov = np.linalg.inv(Wsum)
        return cov @ b, cov

    res = {}
    for lab, lst in (("saw", saws), ("total", tots)):
        m, C = combine(lst)
        rb, rr = m[1] / m[0], m[2] / m[0]
        # ошибки отношений линеаризацией
        J = np.array([[-m[1] / m[0] ** 2, 1 / m[0], 0, 0], [-m[2] / m[0] ** 2, 0, 1 / m[0], 0]])
        Er = np.sqrt(np.diag(J @ C @ J.T))
        res[lab] = {"mean": m.tolist(), "cov": C.tolist(), "BG_ratio": [float(rb), float(Er[0])], "RG_ratio": [float(rr), float(Er[1])]}
        print(f"{lab:5s}: G {m[0]:+.2f} ± {np.sqrt(C[0, 0]):.2f} ммаг²; Cov(BP,G)/Var(G) {rb:.2f} ± {Er[0]:.2f}, Cov(RP,G)/Var(G) {rr:.2f} ± {Er[1]:.2f} (пыль 1,33 / 0,75)", flush=True)
    json.dump(res, open(S.OUT / "sf_annual_colour3.json", "w"), indent=1)
