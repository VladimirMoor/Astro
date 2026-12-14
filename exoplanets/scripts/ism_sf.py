"""Структурная функция блеска во времени для каждой звезды: как расходится блеск двух наблюдений с интервалом Δt.

Пыль: за Δt луч сдвигается в облаке на Δx = v·d_облака·Δt (v = |μ_звезды − μ_облака|), и вклад пыли в квадрат
расхождения растёт как Δx^(2β). Быстрые звёзды при том же Δt «проходят» больше пыли. Если сигнал — пыль, вклад
звёзд разной скорости ляжет на одну кривую по Δx, а не по Δt. Собственная переменность звёзд и систематика Gaia о
скорости относительно облака не знают и легли бы на одну кривую по Δt.

Метод:
- пары «за облаком (E > 0,5) — без пыли (E < 0,3)» с тем же G, Teff, log g (как в седьмой части REPORT.md);
- для каждой звезды: выбросы > 5 MAD вокруг кубического полинома убраны; все пары наблюдений G разбиты по Δt;
  в каждом бине SF = (1,4826·медиана|Δm|)² − медиана(σ_i² + σ_j²), ммаг² (|Δm| вокруг нуля, чтобы дрейф входил);
- вклад пыли D(Δt) = среднее SF у звёзд за облаком − у их партнёров (отсечение 8σ), отдельно для третей по v;
- подгонка D = A_облака · (Δx/15 а.е.)^(2β) против D = A_облака · (Δt/1 год)^(2α) по тем же точкам.
Кэш: data/ism_trends/<name>_sf.npz. Запуск: <python> scripts/ism_sf.py [sf | fit]
"""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_chroma import FIELDS, pairs  # noqa: E402
from ism_colour_trends import CACHE, OUT, robust_sd  # noqa: E402

CLOUD = {"ophiuchus": ((-7.0, -25.5), 139), "taurus": ((7.0, -21.0), 140), "cra": ((4.3, -27.3), 152),
         "lupus": ((-15.0, -23.0), 155), "chamaeleon": ((-22.2, 0.3), 190), "perseus": ((6.0, -9.0), 300),
         "orionA": ((1.2, 0.3), 400)}
MATCH = (("phot_g_mean_mag", 0.1), ("teff", 100.0), ("logg", 0.15))
EDGES = np.array([0.0, 0.01, 0.05, 0.15, 0.4, 0.8, 1.5, 2.5, 3.5, 4.5, 6.0])  # годы
NB = len(EDGES) - 1


def star_sf(t, g, sg):
    tt = t - t.mean()
    keep = np.ones(len(g), bool)
    for _ in range(3):
        c = np.polyfit(tt[keep], g[keep], 3)
        r = g - np.polyval(c, tt)
        mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        new = np.abs(r) < 5 * max(mad, 1e-4)
        if new.sum() < 20:
            break
        keep = new
    t, g, sg = t[keep], g[keep], sg[keep]
    i, j = np.triu_indices(len(t), 1)
    dt = np.abs(t[i] - t[j])
    dm = 1e3 * (g[i] - g[j])
    nz = 1e6 * (sg[i] ** 2 + sg[j] ** 2)
    k = np.digitize(dt, EDGES) - 1
    sf = np.full(NB, np.nan)
    n = np.zeros(NB, int)
    lag = np.full(NB, np.nan)
    for b in range(NB):
        m = k == b
        n[b] = m.sum()
        if n[b] >= 8:
            x = dm[m]
            # разброс вокруг нуля, а не вокруг медианы: плавный дрейф даёт Δm одного знака и должен войти в SF
            sf[b] = (1.4826 * np.median(np.abs(x))) ** 2 - np.median(nz[m])
            lag[b] = np.median(dt[m])
    return sf, n, lag


def compute_sf(name):
    f = CACHE / f"{name}_sf.npz"
    if f.exists():
        return
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    need = np.unique(s["source_id"][np.r_[a, b]])
    ep = np.load(CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel] / 365.25
    g = ep["g_mag"][sel].astype(float)
    sg = 1.0857 / ep["g_flux_over_error"][sel].astype(float)
    ok = np.isfinite(t) & np.isfinite(g) & np.isfinite(sg) & (sg > 0)
    sid, t, g, sg = sid[ok], t[ok], g[ok], sg[ok]
    o = np.argsort(sid, kind="stable")
    sid, t, g, sg = sid[o], t[o], g[o], sg[o]
    cut = np.flatnonzero(np.diff(sid)) + 1
    ids, SF, N, LAG = [], [], [], []
    for p, q in zip(np.r_[0, cut], np.r_[cut, len(sid)]):
        if q - p < 25:
            continue
        sf, n, lag = star_sf(t[p:q], g[p:q], sg[p:q])
        ids.append(sid[p])
        SF.append(sf)
        N.append(n)
        LAG.append(lag)
    np.savez(f, source_id=np.array(ids), sf=np.array(SF), n=np.array(N), lag=np.array(LAG))
    print(name, "звёзд", len(ids), flush=True)


def cloud_cells(name, ngroups=3, nboot=200, seed=11, clip=8.0, rot=0.0):
    """rot — повернуть движение облака на угол (град.) для проверки."""
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    z = np.load(CACHE / f"{name}_sf.npz")
    o = np.argsort(z["source_id"])
    zid, SF, LAG = z["source_id"][o], z["sf"][o], z["lag"][o]

    def idx(ix):
        j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
        return np.where(zid[j] == s["source_id"][ix], j, -1)
    ja, jb = idx(a), idx(b)
    ok = (ja >= 0) & (jb >= 0)
    a, b, ja, jb = a[ok], b[ok], ja[ok], jb[ok]
    (px, py), dc = CLOUD[name]
    if rot:
        r_ = np.radians(rot)
        px, py = px * np.cos(r_) - py * np.sin(r_), px * np.sin(r_) + py * np.cos(r_)
    v = np.hypot(s["pmra"][a] - px, s["pmdec"][a] - py)  # мсд/год
    q = np.quantile(v, np.linspace(0, 1, ngroups + 1))
    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(ngroups):
        m = (v >= q[gi]) & (v <= q[gi + 1])
        vg = float(np.median(v[m]))
        for k in range(NB):
            x, y = SF[ja[m], k], SF[jb[m], k]
            mm = np.isfinite(x) & np.isfinite(y)
            x, y = x[mm], y[mm]
            if len(x) < 50:
                continue
            lim = clip * robust_sd(np.r_[x, y]) + abs(np.median(np.r_[x, y]))
            xa, ya = x[np.abs(x) < lim], y[np.abs(y) < lim]
            D = float(xa.mean() - ya.mean())
            bs = []
            for _ in range(nboot):
                jj = rng.integers(0, len(x), len(x))
                xx, yy = x[jj], y[jj]
                bs.append(xx[np.abs(xx) < lim].mean() - yy[np.abs(yy) < lim].mean())
            lag = float(np.nanmedian(LAG[ja[m], k]))
            rows.append({"name": name, "group": gi, "v": vg, "bin": k, "lag": lag, "dx": vg * 1e-3 * dc * lag,
                         "D": D, "D_err": float(np.std(bs)), "n": int(len(x)), "sf_lo": float(ya.mean())})
    return rows


def fit_offset(rows, lag_min=0.3):
    """D = A_облака·(Δx/15)^(2β) + сдвиг_(облако, бин лага): сдвиг поглощает всё, что не зависит от скорости звезды
    (собственная переменность, систематика по времени); β задаётся только тем, как D растёт со скоростью при том же Δt."""
    rr = [r for r in rows if r["lag"] >= lag_min and r["D_err"] > 0]
    names = sorted({r["name"] for r in rr})
    keys = sorted({(r["name"], r["bin"]) for r in rr})
    ci = np.array([names.index(r["name"]) for r in rr])
    oi = np.array([keys.index((r["name"], r["bin"])) for r in rr])
    dx = np.array([r["dx"] for r in rr])
    D = np.array([r["D"] for r in rr])
    e = np.array([r["D_err"] for r in rr])
    k = len(names)

    def res(p):
        return (np.exp(p[ci]) * (dx / 15) ** (2 * p[k]) + p[k + 1 + oi] - D) / e
    r = least_squares(res, np.r_[np.full(k, np.log(5.0)), 0.4, np.zeros(len(keys))])
    chi = float((r.fun ** 2).sum())
    dof = len(D) - len(r.x)
    err = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)) * max(chi / dof, 1))
    return {"var": "dx+offset", "slope": float(r.x[k]), "slope_err": float(err[k]), "chi2": chi, "dof": dof, "n": len(D),
            "A": {n: float(np.exp(r.x[i])) for i, n in enumerate(names)},
            "offset_median": float(np.median(r.x[k + 1:]))}


def fit(rows, var="dx", x0=15.0, lag_min=0.1):
    rr = [r for r in rows if r["lag"] >= lag_min and r["D_err"] > 0]
    names = sorted({r["name"] for r in rr})
    ci = np.array([names.index(r["name"]) for r in rr])
    x = np.array([r[var] for r in rr])
    D = np.array([r["D"] for r in rr])
    e = np.array([r["D_err"] for r in rr])
    k = len(names)

    def res(p):
        return (np.exp(p[ci]) * (x / x0) ** (2 * p[k]) - D) / e
    r = least_squares(res, np.r_[np.full(k, np.log(max(np.median(D), 1e-2))), 0.4])
    chi = float((r.fun ** 2).sum())
    dof = len(D) - k - 1
    err = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)) * max(chi / dof, 1))
    return {"var": var, "slope": float(r.x[k]), "slope_err": float(err[k]), "chi2": chi, "dof": dof, "n": len(D),
            "A": {n: float(np.exp(r.x[i])) for i, n in enumerate(names)}}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "sf"
    if mode == "sf":
        for n in CLOUD:
            compute_sf(n)
    else:
        rows = []
        for n in CLOUD:
            c = cloud_cells(n)
            rows += c
            for gi in range(3):
                cc = [r for r in c if r["group"] == gi]
                print(f"{n:10s} v={cc[0]['v']:5.1f} мсд/год | " + " ".join(f"[{r['lag']:.2f}г {r['dx']:.1f}а.е. D{r['D']:+.1f}±{r['D_err']:.1f}]" for r in cc), flush=True)
        res = {"cells": rows}
        for lm in (0.1, 0.3):
            res[f"fit_dx_lag{lm}"] = fit(rows, "dx", 15.0, lm)
            res[f"fit_dt_lag{lm}"] = fit(rows, "lag", 1.0, lm)
            for k in ("dx", "dt"):
                f = res[f"fit_{k}_lag{lm}"]
                print(f"лаг ≥ {lm} г, по {k}: наклон {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}", flush=True)
        f = fit_offset(rows)
        res["fit_dx_offset"] = f
        print(f"со свободным сдвигом на каждый лаг: β {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}", flush=True)
        for rot in (90, 180):
            rr = []
            for n in CLOUD:
                rr += cloud_cells(n, rot=rot, nboot=50)
            f = fit_offset(rr)
            g = fit(rr, "dx", 15.0, 0.3)
            res[f"rot{rot}"] = {"offset": f, "dx": g}
            print(f"движение облака повёрнуто на {rot}°: β(сдвиг) {f['slope']:.3f} ± {f['slope_err']:.3f} χ² {f['chi2']:.1f}/{f['dof']};  "
                  f"по Δx {g['slope']:.3f} χ² {g['chi2']:.1f}/{g['dof']}", flush=True)
        json.dump(res, open(OUT / "sf_fit.json", "w"), indent=1)
