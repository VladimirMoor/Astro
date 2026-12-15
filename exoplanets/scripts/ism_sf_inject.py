"""Тест с искусственной пылью (четырнадцатая часть REPORT.md).

В настоящие кривые блеска звёзд без пыли (партнёров) с их настоящими эпохами и шумом добавляется синтетический
пылевой экран с известным β. Геометрия — как у звезды за облаком из той же пары: её собственное движение, расстояние,
движение облака; плюс годичное движение Gaia (параллактический сдвиг луча).
- Экран: дробное броуновское поле (Hurst H = β) вдоль пути луча в облаке, x(t) = (1 − f)·O⊥(t) + d_c·(μ − μ_облака)·t;
  ковариация C_ij = ½(|x_i|^(2H) + |x_j|^(2H) − |x_i − x_j|^(2H)), нормировка: SF(15 а.е.) = AMP.
- Клочковатость: амплитуда каждой звезды умножается на m = exp(s·n − s²) (n ~ N(0,1), ⟨m²⟩ = 1).
- Цвет пыли: ΔBP = 1,33·ΔG, ΔRP = 0,75·ΔG.
Для каждой звезды считаются SF без добавки и с добавкой (медианная и линейная оценки), дальше тот же анализ:
избыток = SF(с пылью) − SF(без пыли) той же звезды, трети по скорости, β по Δx, по Δt, β_v, β_t, цвет.
Запуск: <python> scripts/ism_sf_inject.py run [облака] | fit. Кэш: data/ism_trends/<name>_inj.npz; выход: sf_inject.json."""
import json
import zlib
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ism_sf as S  # noqa: E402

AMP = 10.0  # ммаг² при 15 а.е.
SCEN = [("b0.38_gauss", 0.38, 0.0), ("b0.38_clumpy", 0.38, 1.0), ("b0.60_clumpy", 0.60, 1.0)]
MAXPAIRS = 4000


def screen(x, H, rng):
    """Дробное броуновское поле в точках x (N×2, а.е.), нормировка SF(15 а.е.) = 1 (безразмерно)."""
    r0 = np.hypot(*(x - x[0]).T)
    d = np.hypot(x[:, None, 0] - x[None, :, 0], x[:, None, 1] - x[None, :, 1])
    C = 0.5 * (r0[:, None] ** (2 * H) + r0[None, :] ** (2 * H) - d ** (2 * H)) / 15.0 ** (2 * H)
    w, U = np.linalg.eigh(C)
    return U @ (np.sqrt(np.clip(w, 0, None)) * rng.standard_normal(len(x)))


def run(name):
    f = S.CACHE / f"{name}_inj.npz"
    if f.exists():
        return
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    if len(a) > MAXPAIRS:
        k = np.sort(rng.choice(len(a), MAXPAIRS, replace=False))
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
        path = np.c_[f1 * oa + dc * 1e-3 * (pma - px) * ty, f1 * od + dc * 1e-3 * (pmd - py) * ty]
        rec = {"orig_mad": S.star_sf3(tt, g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec),
               "orig_ms": S.star_sf3(tt, g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec, est="ms")}
        n = rng.standard_normal()
        for lab, H, sint in SCEN:
            z = screen(path, H, rng) * np.sqrt(AMP) * 1e-3 * np.exp(sint * n - sint ** 2)  # зв. вел.
            for est in ("mad", "ms"):
                rec[f"{lab}_{est}"] = S.star_sf3(tt, g[p:q] + z, bp[p:q] + 1.33 * z, rp[p:q] + 0.75 * z, sg[p:q], ra, dec, est=est)
        for k, v in rec.items():
            out.setdefault(k, []).append(v)
        ids.append(sid[p])
        idx_a.append(ia)
    np.savez(f, source_id=np.array(ids), idx_a=np.array(idx_a), **{k: np.array(v) for k, v in out.items()})
    print(name, "звёзд", len(ids), flush=True)


def cells(name, key, est, clip=1e9, nboot=100, seed=4, pm=None, plx_w=1.0, sig_pm=0.0, tag="inj", sel=None):
    s, V, a, b = S.pairs(name, *S.FIELDS[name], match=S.MATCH)
    z = np.load(S.CACHE / f"{name}_{tag}.npz")
    ia = z["idx_a"]
    RI, RO = z[f"{key}_{est}"], z[f"orig_{est}"]
    if sel is not None:  # подвыборка по звёздам за облаком: sel(s, ia, ia) -> маска
        m_ = sel(s, ia, ia)
        ia, RI, RO = ia[m_], RI[m_], RO[m_]
    (px, py), dc = S.CLOUD[name]
    if pm is not None:
        px, py = pm
    ua, ud = dc * 1e-3 * (s["pmra"][ia] - px), dc * 1e-3 * (s["pmdec"][ia] - py)
    f1 = plx_w * (1.0 - np.clip(dc / s["dist"][ia], 0, 1))
    v = np.hypot(s["pmra"][ia] - px, s["pmdec"][ia] - py)
    q = np.quantile(v, [0, 1 / 3, 2 / 3, 1])
    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(3):
        m = (v >= q[gi]) & (v <= q[gi + 1])
        for k in range(S.NB):
            A_, B_ = RI[m, k], RO[m, k]
            cols = [0, 7, 8]
            mm = np.all(np.isfinite(A_[:, cols]), 1) & np.all(np.isfinite(B_[:, cols]), 1)
            if mm.sum() < 50:
                continue
            Rm = B_[mm]
            dx2 = f1[m][mm] ** 2 * Rm[:, 3] + 2 * f1[m][mm] * (ua[m][mm] * Rm[:, 4] + ud[m][mm] * Rm[:, 5]) + (ua[m][mm] ** 2 + ud[m][mm] ** 2 + (dc * 1e-3 * sig_pm) ** 2) * Rm[:, 6]
            dx_eff = float(np.mean(np.maximum(dx2, 0) ** (S.P_EFF / 2)) ** (1 / S.P_EFF))
            X, Y = A_[mm][:, cols], B_[mm][:, cols]
            lim = np.array([clip * S.robust_sd(np.r_[X[:, c], Y[:, c]]) + abs(np.median(np.r_[X[:, c], Y[:, c]])) for c in range(3)])

            def est_(X, Y):
                kx, ky = np.all(np.abs(X) < lim, 1), np.all(np.abs(Y) < lim, 1)
                return X[kx].mean(0) - Y[ky].mean(0)
            D = est_(X, Y)
            bs = np.array([est_(X[j], Y[j]) for j in (rng.integers(0, len(X), len(X)) for _ in range(nboot))])
            rows.append({"name": name, "group": gi, "bin": k, "lag": float(np.nanmedian(Rm[:, 2])), "dx": dx_eff,
                         "v": float(np.median(v[m])), "D": float(D[0]), "D_err": float(bs[:, 0].std()),
                         "BG": float(D[1]), "RG": float(D[2]), "n": int(mm.sum())})
    return rows


def fit_all():
    sys.argv = [sys.argv[0]]
    import ism_sf_exponents as E
    res = {}
    for lab, H, sint in SCEN:
        for est in ("mad", "ms"):
            for clip in (8.0, 1e9):
                rows = []
                for n in S.CLOUD:
                    rows += cells(n, lab, est, clip)
                r = E.exponents(rows)
                r["fit_dx"], r["fit_dt"], r["fit_offset"] = S.fit(rows, "dx", 15.0, 0.3), S.fit(rows, "lag", 1.0, 0.3), S.fit_offset(rows, 0.3)
                rr = [x for x in rows if x["lag"] >= 0.3]
                r["BP/G"] = float(sum(x["BG"] for x in rr) / sum(x["D"] for x in rr))
                r["RP/G"] = float(sum(x["RG"] for x in rr) / sum(x["D"] for x in rr))
                r["A_mean"] = float(np.mean(list(r["fit_dx"]["A"].values())))
                key = f"{lab}_{est}_clip{clip:g}"
                res[key] = r
                ds = r["diff_separate"]
                print(f"{key:28s} заложено β {H} | β_v {r['beta_v']['beta']:.3f} ± {r['beta_v']['err']:.3f} | β_t {ds['beta_t']:.3f} ± {ds['err_t']:.3f} | "
                      f"по Δx {r['fit_dx']['slope']:.3f} ± {r['fit_dx']['slope_err']:.3f} (χ² {r['fit_dx']['chi2']:.0f}, по Δt {r['fit_dt']['chi2']:.0f}) | "
                      f"со сдвигом {r['fit_offset']['slope']:.3f} ± {r['fit_offset']['slope_err']:.3f} | A {r['A_mean']:.1f} (заложено {AMP}) | "
                      f"цвет {r['BP/G']:.2f}/{r['RP/G']:.2f}", flush=True)
    json.dump(res, open(S.OUT / "sf_inject.json", "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        for n in (sys.argv[2:] or S.CLOUD):
            run(n)
    else:
        fit_all()
