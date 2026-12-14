"""Проверка годичного параллакса пыли на искусственной пыли (часть 22 REPORT.md). Как в ism_sf_inject.py, но:
узкие окна интервалов из ism_sf_annual.py и два экрана: путь луча с годичным движением Gaia (геометрия как есть)
и без него (пыль «не видит» параллакса, только собственное движение). Для каждого — профиль χ² по весу параллакса w
в модели (как sf_plxscan.json для данных) и «пила» (полгода против соседних целых лет).
Клочковатый экран β = 0,38, AMP = 10 ммаг² на 15 а.е. Кэш data/ism_trends/<name>_injann.npz; выход sf_inject_annual.json."""
import json
import pathlib
import sys
import zlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402
import ism_sf_annual as AN  # noqa: E402
import ism_sf_inject as I  # noqa: E402

S.EDGES, S.NB = AN.EDGES_A, len(AN.EDGES_A) - 1
H, SINT = 0.38, 1.0


def run(name):
    f = S.CACHE / f"{name}_injann.npz"
    if f.exists():
        return
    rng = np.random.default_rng(zlib.crc32(name.encode()) + 7)
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    if len(a) > I.MAXPAIRS:
        k = np.sort(rng.choice(len(a), I.MAXPAIRS, replace=False))
        a, b = a[k], b[k]
    (px, py), dc = S.CLOUD[name]
    geo = {int(s["source_id"][j]): (s["ra"][j], s["dec"][j], s["pmra"][i], s["pmdec"][i], s["dist"][i], i) for i, j in zip(a, b)}
    ep = np.load(S.CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, list(geo))
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g, bp, rp = (ep[k][sel].astype(float) for k in ("g_mag", "bp_mag", "rp_mag"))
    sg = 1.0857 / ep["g_flux_over_error"][sel].astype(float)
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg) & (sg > 0)
    sid, t, g, bp, rp, sg = sid[ok], t[ok], g[ok], bp[ok], rp[ok], sg[ok]
    o = np.argsort(sid, kind="stable")
    sid, t, g, bp, rp, sg = sid[o], t[o], g[o], bp[o], rp[o], sg[o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, idx_a, out = [], [], {}
    for p, q in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        if q - p < 25:
            continue
        ra, dec, pma, pmd, dist, ia = geo[int(sid[p])]
        tt = t[p:q]
        X = S.gaia_xyz(tt)
        al, de = np.radians(ra), np.radians(dec)
        oa = -np.sin(al) * X[0] + np.cos(al) * X[1]
        od = -np.sin(de) * np.cos(al) * X[0] - np.sin(de) * np.sin(al) * X[1] + np.cos(de) * X[2]
        f1 = 1 - min(dc / dist, 1)
        ty = tt / 365.25
        pm_a, pm_d = dc * 1e-3 * (pma - px) * ty, dc * 1e-3 * (pmd - py) * ty
        rec = {"orig_ms": S.star_sf3(tt, g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec, est="ms")}
        n = rng.standard_normal()
        for lab, w in (("plx", 1.0), ("noplx", 0.0)):
            path = np.c_[w * f1 * oa + pm_a, w * f1 * od + pm_d]
            z = I.screen(path, H, rng) * np.sqrt(I.AMP) * 1e-3 * np.exp(SINT * n - SINT ** 2)
            rec[f"{lab}_ms"] = S.star_sf3(tt, g[p:q] + z, bp[p:q] + 1.33 * z, rp[p:q] + 0.75 * z, sg[p:q], ra, dec, est="ms")
        for k, v in rec.items():
            out.setdefault(k, []).append(v)
        ids.append(sid[p])
        idx_a.append(ia)
    np.savez(f, source_id=np.array(ids), idx_a=np.array(idx_a), **{k: np.array(v) for k, v in out.items()})
    print(name, "звёзд", len(ids), flush=True)


def saw(rows):
    O, E = [], []
    for g in range(3):
        ob = {r["bin"]: r for r in rows if r["group"] == g}
        for name in {r["name"] for r in rows}:
            ob = {r["bin"]: r for r in rows if r["group"] == g and r["name"] == name}
            for mid, lo, hi in ((4, 2, 6), (8, 6, 10)):
                if all(k in ob for k in (mid, lo, hi)):
                    O.append(ob[mid]["D"] - (ob[lo]["D"] + ob[hi]["D"]) / 2)
                    E.append(np.sqrt(ob[mid]["D_err"] ** 2 + (ob[lo]["D_err"] ** 2 + ob[hi]["D_err"] ** 2) / 4))
    O, E = np.array(O), np.array(E)
    w = E ** -2
    return float((w * O).sum() / w.sum()), float(w.sum() ** -0.5)


if __name__ == "__main__":
    for n in S.CLOUD:
        run(n)
    res = {}
    for lab in ("plx", "noplx"):
        prof = []
        for w in (0, 0.5, 1, 1.5, 2, 3):
            rows = []
            for n in S.CLOUD:
                rows += [r for r in I.cells(n, lab, "ms", nboot=40, plx_w=w, tag="injann") if r["bin"] in AN.WIN]
            f = S.fit(rows, "dx", 15.0, 0.3)
            prof.append({"w": w, "chi2": f["chi2"], "dof": f["dof"], "beta": f["slope"]})
            if w == 1:
                sw = saw(rows)
        res[lab] = {"profile": prof, "saw": sw}
        print(f"заложено {lab}: пила {sw[0]:+.2f} ± {sw[1]:.2f} ммаг² (AMP 10); χ² по w: " + ", ".join(f"{p['w']}: {p['chi2']:.1f}" for p in prof), flush=True)
    json.dump(res, open(S.OUT / "sf_inject_annual.json", "w"), indent=1)
