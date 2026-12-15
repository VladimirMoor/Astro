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


# ---------------------------------------------------------------------------------------------------------------
# Поправка на движение Gaia вокруг Солнца (параллактический сдвиг луча).
# Луч от Gaia к звезде пересекает облако (расстояние d_c) в точке (1 − f)·O + f·S, f = d_c/d_звезды, где O и S —
# положения Gaia и звезды поперёк луча. Собственные движения Gaia барицентрические, поэтому годичное движение Gaia
# (~1,01 а.е. по орбите) в v·d·Δt не входит. Полный сдвиг луча относительно облака между эпохами i и j:
#   Δx = (1 − f)·(O_j − O_i)⊥ + d_c·(μ_звезды − μ_облака)·(t_j − t_i)   [а.е.; d в пк, μ в сд/год]
# Для каждой звезды и бина лага храним средние по парам ⟨|ΔO|²⟩, ⟨ΔO_α·Δt⟩, ⟨ΔO_δ·Δt⟩, ⟨Δt²⟩: из них ⟨|Δx|²⟩
# считается для любого движения облака (повёрнутого — для проверки) и любого f.
# Кэш: data/ism_trends/<name>_sf2.npz. Запуск: <python> scripts/ism_sf.py sf2 | plx

_EARTH = None


def gaia_xyz(t_days):
    """Барицентрическое положение Gaia (а.е., ICRS) на сутки TCB от J2010.0: Солнце + 1,01·(Земля − Солнце) (точка L2)."""
    global _EARTH
    if _EARTH is None:
        from astropy.coordinates import get_body_barycentric
        from astropy.time import Time
        grid = np.arange(1500.0, 3800.0, 0.5)
        tt = Time(2455197.5 + grid, format="jd", scale="tcb")
        e = get_body_barycentric("earth", tt).xyz.to("au").value
        su = get_body_barycentric("sun", tt).xyz.to("au").value
        _EARTH = (grid, su + 1.01 * (e - su))
    grid, xyz = _EARTH
    return np.array([np.interp(t_days, grid, xyz[k]) for k in range(3)])


def star_sf2(t, g, sg, ra, dec, est="mad"):
    """Как star_sf, плюс средние по парам для сдвига луча. t — сутки от J2010.0.
    est="ms": линейная оценка SF = среднее Δm² − среднее (σ_i² + σ_j²) вместо медианной (MAD²); медианная оценка
    нелинейна для редких крупных изменений (перемежающаяся пыль) и может искажать рост с интервалом."""
    tt = t - t.mean()
    keep = np.ones(len(g), bool)
    for _ in range(3):
        c = np.polyfit(tt[keep] / 365.25, g[keep], 3)
        r = g - np.polyval(c, tt / 365.25)
        mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        new = np.abs(r) < 5 * max(mad, 1e-4)
        if new.sum() < 20:
            break
        keep = new
    t, g, sg = t[keep], g[keep], sg[keep]
    a, d = np.radians(ra), np.radians(dec)
    X = gaia_xyz(t)
    oa = -np.sin(a) * X[0] + np.cos(a) * X[1]
    od = -np.sin(d) * np.cos(a) * X[0] - np.sin(d) * np.sin(a) * X[1] + np.cos(d) * X[2]
    i, j = np.triu_indices(len(t), 1)
    dts = (t[j] - t[i]) / 365.25  # со знаком
    dt = np.abs(dts)
    dm = 1e3 * (g[i] - g[j])
    nz = 1e6 * (sg[i] ** 2 + sg[j] ** 2)
    dA, dD = oa[j] - oa[i], od[j] - od[i]
    k = np.digitize(dt, EDGES) - 1
    out = np.full((NB, 7), np.nan)  # sf, n, lag, <|ΔO|²>, <ΔO_α Δt>, <ΔO_δ Δt>, <Δt²>
    for b in range(NB):
        m = k == b
        n = m.sum()
        out[b, 1] = n
        if n >= 8:
            if est == "ms":
                out[b, 0] = np.mean(dm[m] ** 2) - np.mean(nz[m])
            else:
                out[b, 0] = (1.4826 * np.median(np.abs(dm[m]))) ** 2 - np.median(nz[m])
            out[b, 2] = np.median(dt[m])
            out[b, 3] = np.mean(dA[m] ** 2 + dD[m] ** 2)
            out[b, 4] = np.mean(dA[m] * dts[m])
            out[b, 5] = np.mean(dD[m] * dts[m])
            out[b, 6] = np.mean(dts[m] ** 2)
    return out


def compute_sf2(name, est="mad"):
    f = CACHE / f"{name}_sf2{'ms' if est == 'ms' else ''}.npz"
    if f.exists():
        return
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep = np.load(CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g = ep["g_mag"][sel].astype(float)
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
        R.append(star_sf2(t[p:q], g[p:q], sg[p:q], ra, dec, est=est))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R))
    print(name, "звёзд", len(ids), flush=True)


P_EFF = 0.84  # 2β: эффективный сдвиг ячейки = (среднее по звёздам ⟨Δx²⟩^(p/2))^(1/p)


def cloud_cells2(name, ngroups=3, nboot=200, seed=11, clip=8.0, rot=0.0, plx=True, cache="sf2", sel=None, swap=False, pm=None, plx_w=1.0, sig_pm=0.0):
    """Как cloud_cells, но Δx ячейки — среднеквадратичный сдвиг луча по парам каждой звезды, с параллактическим
    членом (plx=True) или без него (plx=False: только v·d·Δt, но тем же способом усреднения).
    sel(s, a, b) -> маска пар (подвыборка); swap=True — нулевой тест: «за облаком» и партнёр меняются ролями,
    трети и сдвиг считаются по собственному движению партнёра (D тогда = партнёр − звезда за облаком)."""
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    if sel is not None:
        m_ = sel(s, a, b)
        a, b = a[m_], b[m_]
    if swap:
        a, b = b, a
    z = np.load(CACHE / f"{name}_{cache}.npz")
    o = np.argsort(z["source_id"])
    zid, R = z["source_id"][o], z["r"][o]

    def idx(ix):
        j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
        return np.where(zid[j] == s["source_id"][ix], j, -1)
    ja, jb = idx(a), idx(b)
    ok = (ja >= 0) & (jb >= 0)
    a, b, ja, jb = a[ok], b[ok], ja[ok], jb[ok]
    (px, py), dc = CLOUD[name]
    if callable(pm):  # движение облака своё для каждой звезды: pm(s, a) -> (массив pmra, массив pmdec)
        px, py = pm(s, a)
    elif pm is not None:
        px, py = pm
    if rot:
        r_ = np.radians(rot)
        px, py = px * np.cos(r_) - py * np.sin(r_), px * np.sin(r_) + py * np.cos(r_)
    ua = dc * 1e-3 * (s["pmra"][a] - px)  # а.е./год
    ud = dc * 1e-3 * (s["pmdec"][a] - py)
    f1 = plx_w * (1.0 - np.clip(dc / s["dist"][a], 0, 1)) if plx else np.zeros(len(a))
    v = np.hypot(s["pmra"][a] - px, s["pmdec"][a] - py)
    q = np.quantile(v, np.linspace(0, 1, ngroups + 1))
    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(ngroups):
        m = (v >= q[gi]) & (v <= q[gi + 1])
        vg = float(np.median(v[m]))
        for k in range(NB):
            Ra, Rb = R[ja[m], k], R[jb[m], k]
            x, y = Ra[:, 0], Rb[:, 0]
            mm = np.isfinite(x) & np.isfinite(y)
            if mm.sum() < 50:
                continue
            Rm = Ra[mm]
            dx2 = (f1[m][mm] ** 2 * Rm[:, 3] + 2 * f1[m][mm] * (ua[m][mm] * Rm[:, 4] + ud[m][mm] * Rm[:, 5])
                   + (ua[m][mm] ** 2 + ud[m][mm] ** 2 + (dc * 1e-3 * sig_pm) ** 2) * Rm[:, 6])  # sig_pm: разброс движений пыли
            dx_eff = float(np.mean(np.maximum(dx2, 0) ** (P_EFF / 2)) ** (1 / P_EFF))
            x, y = x[mm], y[mm]
            lim = clip * robust_sd(np.r_[x, y]) + abs(np.median(np.r_[x, y]))
            xa, ya = x[np.abs(x) < lim], y[np.abs(y) < lim]
            D = float(xa.mean() - ya.mean())
            bs = []
            for _ in range(nboot):
                jj = rng.integers(0, len(x), len(x))
                xx, yy = x[jj], y[jj]
                bs.append(xx[np.abs(xx) < lim].mean() - yy[np.abs(yy) < lim].mean())
            lag = float(np.nanmedian(Rm[:, 2]))
            rows.append({"name": name, "group": gi, "v": vg, "bin": k, "lag": lag, "dx": dx_eff, "dx_pm": vg * 1e-3 * dc * lag,
                         "plx_share": float(np.median(f1[m][mm] ** 2 * Rm[:, 3] / np.maximum(dx2, 1e-9))),
                         "D": D, "D_err": float(np.std(bs)), "n": int(len(x))})
    return rows


# ---------------------------------------------------------------------------------------------------------------
# Цвет во времени. Для каждой пары эпох берём ΔG, ΔBP, ΔRP одного прохода. Робастная ковариация
# Cov(ΔX, ΔG) = [(1,4826·мед|ΔX+ΔG|)² − (1,4826·мед|ΔX−ΔG|)²] / 4 не смещается шумом: шумы полос независимы.
# Пыль: ΔX = k_X·ΔA, поэтому избыток Cov(ΔX,ΔG) / избыток Var(ΔG) = k_X/k_G ≈ 1,33 (BP) и 0,75 (RP).
# Кэш: data/ism_trends/<name>_sf3.npz. Запуск: <python> scripts/ism_sf.py sf3 [облака] | colour

def star_sf3(t, g, bp, rp, sg, ra, dec, est="mad"):
    out2 = star_sf2(t, g, sg, ra, dec, est=est)  # SF_G и средние для сдвига луча (с той же чисткой выбросов по G)
    tt = t - t.mean()
    keep = np.ones(len(g), bool)
    for _ in range(3):
        c = np.polyfit(tt[keep] / 365.25, g[keep], 3)
        r = g - np.polyval(c, tt / 365.25)
        mad = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        new = np.abs(r) < 5 * max(mad, 1e-4)
        if new.sum() < 20:
            break
        keep = new
    keep &= np.isfinite(bp) & np.isfinite(rp)
    t, g, bp, rp = t[keep], g[keep], bp[keep], rp[keep]
    out = np.full((NB, 3), np.nan)  # cov(BP,G), cov(RP,G), cov(BP,RP)
    if len(t) < 20:
        return np.c_[out2, out]
    i, j = np.triu_indices(len(t), 1)
    dt = np.abs(t[i] - t[j]) / 365.25
    dg, db, dr = (1e3 * (x[i] - x[j]) for x in (g, bp, rp))
    k = np.digitize(dt, EDGES) - 1

    def cov(x, y):
        if est == "ms":
            return np.mean(x * y)
        return ((1.4826 * np.median(np.abs(x + y))) ** 2 - (1.4826 * np.median(np.abs(x - y))) ** 2) / 4
    for b in range(NB):
        m = k == b
        if m.sum() >= 8:
            out[b] = cov(db[m], dg[m]), cov(dr[m], dg[m]), cov(db[m], dr[m])
    return np.c_[out2, out]


def compute_sf3(name):
    f = CACHE / f"{name}_sf3.npz"
    if f.exists():
        return
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep = np.load(CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g = ep["g_mag"][sel].astype(float)
    bp = ep["bp_mag"][sel].astype(float)
    rp = ep["rp_mag"][sel].astype(float)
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
        R.append(star_sf3(t[p:q], g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R))
    print(name, "звёзд", len(ids), flush=True)


def colour_cells(name, ngroups=3, nboot=200, seed=11, clip=8.0, cache="sf3"):
    """Избыток (за облаком − партнёр) Var(ΔG), Cov(ΔBP,ΔG), Cov(ΔRP,ΔG), Cov(ΔBP,ΔRP) по третям скорости и лагам."""
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    z = np.load(CACHE / f"{name}_{cache}.npz")
    o = np.argsort(z["source_id"])
    zid, R = z["source_id"][o], z["r"][o]

    def idx(ix):
        j = np.clip(np.searchsorted(zid, s["source_id"][ix]), 0, len(zid) - 1)
        return np.where(zid[j] == s["source_id"][ix], j, -1)
    ja, jb = idx(a), idx(b)
    ok = (ja >= 0) & (jb >= 0)
    a, b, ja, jb = a[ok], b[ok], ja[ok], jb[ok]
    (px, py), dc = CLOUD[name]
    ua, ud = dc * 1e-3 * (s["pmra"][a] - px), dc * 1e-3 * (s["pmdec"][a] - py)
    f1 = 1.0 - np.clip(dc / s["dist"][a], 0, 1)
    v = np.hypot(s["pmra"][a] - px, s["pmdec"][a] - py)
    q = np.quantile(v, np.linspace(0, 1, ngroups + 1))
    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(ngroups):
        m = (v >= q[gi]) & (v <= q[gi + 1])
        for k in range(NB):
            Ra, Rb = R[ja[m], k], R[jb[m], k]
            cols = [0, 7, 8, 9]
            mm = np.all(np.isfinite(Ra[:, cols]), 1) & np.all(np.isfinite(Rb[:, cols]), 1)
            if mm.sum() < 50:
                continue
            Rm = Ra[mm]
            dx2 = (f1[m][mm] ** 2 * Rm[:, 3] + 2 * f1[m][mm] * (ua[m][mm] * Rm[:, 4] + ud[m][mm] * Rm[:, 5])
                   + (ua[m][mm] ** 2 + ud[m][mm] ** 2) * Rm[:, 6])
            dx_eff = float(np.mean(np.maximum(dx2, 0) ** (P_EFF / 2)) ** (1 / P_EFF))
            X, Y = Ra[mm][:, cols], Rb[mm][:, cols]
            lim = np.array([clip * robust_sd(np.r_[X[:, c], Y[:, c]]) + abs(np.median(np.r_[X[:, c], Y[:, c]])) for c in range(4)])

            def est(X, Y):
                # одна и та же звезда выбрасывается сразу во всех полосах: иначе отношения полос смещаются,
                # потому что хвосты распределений в G и в ковариациях BP/RP отсекались бы у разных звёзд
                kx, ky = np.all(np.abs(X) < lim, 1), np.all(np.abs(Y) < lim, 1)
                return X[kx].mean(0) - Y[ky].mean(0)
            D = est(X, Y)
            bs = []
            for _ in range(nboot):
                jj = rng.integers(0, len(X), len(X))
                bs.append(est(X[jj], Y[jj]))
            bs = np.array(bs)
            rows.append({"name": name, "group": gi, "bin": k, "lag": float(np.nanmedian(Rm[:, 2])), "dx": dx_eff,
                         "D": D.tolist(), "cov": np.cov(bs.T).tolist(), "n": int(mm.sum())})
    return rows


# ---------------------------------------------------------------------------------------------------------------
# Проверка: не калибровка ли «постоянная добавка»? Звёзды одного поля проходят через поле зрения Gaia в одни и те же
# проходы (группы наблюдений ~20 мин). Ошибка калибровки, зависящая от наблюдаемого цвета, общая для всех звёзд
# этого цвета в данном проходе. Пыль на масштабах а.е. у разных звёзд независима (лучи разнесены на тысячи а.е.).
# Поэтому вычитаем из каждой звезды «общую моду» — медиану отклонений звёзд того же наблюдаемого BP−RP (бины 0,1)
# [и той же G — вариант gbin] в том же проходе — и пересчитываем избытки. Кэш: <name>_sf4[g].npz.

GBINS = np.array([0, 13, 16, 17, 18, 19, 25.0])


def common_mode(name, gbin=False, cbin=0.1, nmin=15):
    """Вернуть исправленные G, BP, RP по строкам эпохального файла и сводку общей моды."""
    import pandas as pd
    from ism_colour_trends import load_joined
    s, _ = load_joined(name)
    ep = np.load(CACHE / f"{name}_epoch.npz")
    sid = ep["source_id"]
    t = ep["g_obs_time"].astype(float)
    o = np.argsort(s["source_id"])
    j = np.clip(np.searchsorted(s["source_id"][o], sid), 0, len(o) - 1)
    has = s["source_id"][o][j] == sid
    col = np.where(has, s["bp_rp"][o][j], np.nan)
    gm = np.where(has, s["phot_g_mean_mag"][o][j], np.nan)
    ut = np.unique(t[np.isfinite(t)])
    pas = np.searchsorted(ut[np.r_[True, np.diff(ut) > 0.02]], t, side="right")  # номер прохода
    cell = np.floor(col / cbin).astype("float")
    if gbin:
        cell = cell * 10 + np.digitize(gm, GBINS)
    df = pd.DataFrame({"sid": sid, "p": pas, "c": cell})
    out, summ = {}, {}
    for band in ("g", "bp", "rp"):
        m = ep[f"{band}_mag"].astype(float)
        df["r"] = m - df.assign(m=m).groupby("sid")["m"].transform("median")
        ok = np.isfinite(df["r"]) & np.isfinite(df["c"]) & np.isfinite(t)
        g_ = df[ok].groupby(["p", "c"])["r"]
        cm = g_.transform("median")
        cnt = g_.transform("size")
        corr = np.zeros(len(m))
        corr[np.flatnonzero(ok)] = np.where(cnt.values >= nmin, cm.values, 0.0)
        out[band] = m - corr
        summ[band] = float(1e3 * np.sqrt(np.mean(corr[ok] ** 2)))
    return ep, out, summ


def compute_sf4(name, gbin=False, est="mad"):
    f = CACHE / f"{name}_sf4{'g' if gbin else ''}{'ms' if est == 'ms' else ''}.npz"
    if f.exists():
        return
    e_hi, e_lo, d_min = FIELDS[name]
    s, V, a, b = pairs(name, e_hi, e_lo, d_min, match=MATCH)
    ix = np.unique(np.r_[a, b])
    need = s["source_id"][ix]
    pos = {int(q): (s["ra"][k], s["dec"][k]) for q, k in zip(need, ix)}
    ep, mags, summ = common_mode(name, gbin)
    sid = ep["source_id"]
    sel = np.isin(sid, need)
    sid = sid[sel]
    t = ep["g_obs_time"][sel].astype(float)
    g, bp, rp = mags["g"][sel], mags["bp"][sel], mags["rp"][sel]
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
        R.append(star_sf3(t[p:q], g[p:q], bp[p:q], rp[p:q], sg[p:q], ra, dec, est=est))
        ids.append(sid[p])
    np.savez(f, source_id=np.array(ids), r=np.array(R), cm_rms=np.array([summ["g"], summ["bp"], summ["rp"]]))
    print(name, "звёзд", len(ids), "rms общей моды G/BP/RP, ммаг:", {k: round(v, 2) for k, v in summ.items()}, flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "sf"
    if mode == "sf":
        for n in CLOUD:
            compute_sf(n)
    elif mode in ("sf2", "sf2ms"):
        for n in (sys.argv[2:] or CLOUD):
            compute_sf2(n, est="ms" if mode == "sf2ms" else "mad")
    elif mode == "sf3":
        for n in (sys.argv[2:] or CLOUD):
            compute_sf3(n)
    elif mode in ("sf4", "sf4g", "sf4ms"):
        for n in (sys.argv[2:] or CLOUD):
            compute_sf4(n, gbin=mode == "sf4g", est="ms" if mode == "sf4ms" else "mad")
    elif mode.startswith("colour"):
        cache = {"colour": "sf3", "colour4": "sf4", "colour4g": "sf4g"}[mode]
        clip = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
        rows = []
        for n in CLOUD:
            rows += colour_cells(n, cache=cache, clip=clip, nboot=100)
        suf = {"sf3": "", "sf4": "4", "sf4g": "4g"}[cache] + ("" if clip == 8.0 else f"_c{clip:g}")
        json.dump({"cells": rows}, open(OUT / f"sf_colour_cells{suf}.json", "w"))
        print("ячеек", len(rows))
    elif mode == "plx":
        res = {}
        for tag, plx in (("pm_only", False), ("plx", True)):
            rows = []
            for n in CLOUD:
                rows += cloud_cells2(n, plx=plx)
            res[tag] = {"cells": rows}
            for lm in (0.1, 0.3):
                res[tag][f"fit_dx_lag{lm}"] = fit(rows, "dx", 15.0, lm)
                f = res[tag][f"fit_dx_lag{lm}"]
                print(f"{tag:8s} лаг ≥ {lm} г, по Δx: β {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}", flush=True)
            f = fit_offset(rows, 0.3)
            res[tag]["fit_dx_offset"] = f
            print(f"{tag:8s} со сдвигом на лаг: β {f['slope']:.3f} ± {f['slope_err']:.3f}  χ² {f['chi2']:.1f}/{f['dof']}", flush=True)
            if plx:
                for lm in (0.1, 0.3):
                    f = fit(rows, "lag", 1.0, lm)
                    res[tag][f"fit_dt_lag{lm}"] = f
                    print(f"{tag:8s} лаг ≥ {lm} г, по Δt: χ² {f['chi2']:.1f}/{f['dof']}", flush=True)
                for rot in (90, 180):
                    rr = []
                    for n in CLOUD:
                        rr += cloud_cells2(n, rot=rot, nboot=50)
                    fo, g = fit_offset(rr), fit(rr, "dx", 15.0, 0.3)
                    res[tag][f"rot{rot}"] = {"offset": fo, "dx": g}
                    print(f"повёрнуто на {rot}°: β(сдвиг) {fo['slope']:.3f} ± {fo['slope_err']:.3f} χ² {fo['chi2']:.1f}/{fo['dof']}; "
                          f"по Δx {g['slope']:.3f} χ² {g['chi2']:.1f}/{g['dof']}", flush=True)
        json.dump(res, open(OUT / "sf_plx.json", "w"), indent=1)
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
