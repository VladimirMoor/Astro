"""Общая подгонка: как вклад пыли в тренды блеска растёт со смещением луча зрения Δx и с покраснением E.

Для каждого облака берём пары «звезда за облаком (E > 0,5) — звезда того же поля без пыли (E < 0,3)» с тем же G и
наблюдаемым BP−RP (как в matched_test). Вклад пыли в ячейке = дисперсия наклонов G у звёзд за облаком минус та же
дисперсия у их пар (обычная дисперсия после отсечения явных выбросов: медианная оценка недооценивает тяжелохвостый
сигнал, см. раздел о цвете в REPORT.md). Ячейки: 2 по E × 5 по Δx звезды за облаком (квантили внутри облака).

Модель: D = A_облака · (E/0,7)^(2γ) · (Δx/15 а.е.)^(2β); β и γ общие, A — своя у каждого облака.
β — наклон «структурной функции» пыли: rms изменения столба ∝ Δx^β.
Справочно: β = 5/6 для колмогоровской турбулентности в толще больше Δx; β ≈ 0,375 для HI на масштабах а.е.
(Deshpande et al. 2000).

Запуск: <python с numpy/scipy> scripts/ism_dx_fit.py [match=teff] [tests]
match=teff — партнёры той же истинной Teff и log g (GSP-Phot) и того же G вместо того же видимого цвета
(они честнее: см. «Пыль или активность звёзд» в REPORT.md); файлы получают суффикс _teff.
"""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ism_chroma import FIELDS, MATCH_OBS, pairs  # noqa: E402
from ism_colour_trends import OUT, load_joined, robust_sd  # noqa: E402

# движение облака (мсд/год) и расстояние (пк) — как в REPORT.md
CLOUD = {"ophiuchus": ((-7.0, -25.5), 139), "taurus": ((7.0, -21.0), 140), "cra": ((4.3, -27.3), 152),
         "lupus": ((-15.0, -23.0), 155), "chamaeleon": ((-22.2, 0.3), 190), "perseus": ((6.0, -9.0), 300),
         "orionA": ((1.2, 0.3), 400)}
N_DX, N_E, MIN_PAIRS = 5, 2, 120
MATCH_INTR = (("phot_g_mean_mag", 0.1), ("teff", 100.0), ("logg", 0.15))
ARGS = sys.argv[1:]
MATCH, SUFFIX = (MATCH_INTR, "_teff") if "match=teff" in ARGS else (MATCH_OBS, "")
if "match=teffd" in ARGS:  # + то же расстояние (±15%)
    from ism_activity import add_logdist
    add_logdist()
    dtol = float(next((x.split("=")[1] for x in ARGS if x.startswith("dtol=")), 0.06))  # допуск по lg(расстояния)
    MATCH, SUFFIX = MATCH_INTR + (("logdist", dtol),), "_teffd" if dtol == 0.06 else f"_teffd{dtol:g}"
ARGS = [a for a in ARGS if not a.startswith("dtol=")]
if "emap" in ARGS:  # покраснение облака по 3D-карте Edenhofer et al. 2024 вместо GSP-Phot
    from ism_edenhofer import use_map_extinction
    use_map_extinction()
    SUFFIX += "_emap"
    ARGS = [a for a in ARGS if a != "emap"]
if "match=teffpm" in ARGS:  # + то же собственное движение (±1 мсд/год по каждой оси): тот же Δx и та же кинематика
    MATCH, SUFFIX = MATCH_INTR + (("pmra", 1.0), ("pmdec", 1.0)), "_teffpm"
ARGS = [a for a in ARGS if not a.startswith("match=")]


def cvar(x, lim):
    x = x[np.abs(x) < lim]
    return float(np.var(x, ddof=1))


def rvar(x, lim):
    """Медианная оценка дисперсии (MAD²) — только для сравнения со старым анализом."""
    return float(robust_sd(x) ** 2)


_PAIRS = {}


def cells(name, nboot=200, seed=2, clip=8.0, pm_cloud=None, est="var", dist=None, cloud=None):
    """pm_cloud — подменить движение облака (проверка); cloud — взять Δx как для другого облака (для контроля);
    dist — (d0, d1) ограничить расстояние звёзд за облаком."""
    e_hi, e_lo, d_min = FIELDS[name]
    if name not in _PAIRS:
        _PAIRS[name] = (pairs(name, e_hi, e_lo, d_min, match=MATCH), float(np.median(load_joined(name)[1]["span_yr"])))
    (s, V, a, b), T = _PAIRS[name]
    pm, dc = CLOUD[cloud or name]
    if pm_cloud is not None:
        pm = pm_cloud
    if dist is not None:
        k = (s["dist"][a] >= dist[0]) & (s["dist"][a] < dist[1])
        a, b = a[k], b[k]
    cv = rvar if est == "mad" else cvar
    dx = np.hypot(s["pmra"] - pm[0], s["pmdec"] - pm[1]) * 1e-3 * dc * T
    g = V[:, 1]
    lim = clip * robust_sd(np.r_[g[a], g[b]])
    E = s["ebpminrp"]
    rng = np.random.default_rng(seed)
    out = []
    # мало пар (Южная Корона) — меньше ячеек
    n_e = N_E if len(a) >= N_E * N_DX * MIN_PAIRS * 1.2 else 1
    n_dx = int(min(N_DX, len(a) // (n_e * MIN_PAIRS * 1.1)))
    eq = np.quantile(E[a], np.linspace(0, 1, n_e + 1))
    for i in range(n_e):
        me = (E[a] >= eq[i]) & (E[a] <= eq[i + 1])
        dq = np.quantile(dx[a][me], np.linspace(0, 1, n_dx + 1))
        for k in range(n_dx):
            m = me & (dx[a] >= dq[k]) & (dx[a] <= dq[k + 1])
            if m.sum() < MIN_PAIRS:
                continue
            ga, gb = g[a][m], g[b][m]
            D = cv(ga, lim) - cv(gb, lim)
            bs = []
            for _ in range(nboot):
                j = rng.integers(0, len(ga), len(ga))
                bs.append(cv(ga[j], lim) - cv(gb[j], lim))
            out.append({"name": name, "e_bin": i, "n": int(m.sum()), "E": float(np.median(E[a][m])), "E_partner": float(np.median(E[b][m])), "dx": float(np.median(dx[a][m])),
                        "dx_partner": float(np.median(dx[b][m])), "D": D, "D_err": float(np.std(bs)),
                        "var_lo": cv(gb, lim)})
    return out


def fit(rows, names, fix_gamma=None, beta_per_cloud=False):
    names = [n for n in names if any(r["name"] == n for r in rows)]
    idx = {n: i for i, n in enumerate(names)}
    ci = np.array([idx[r["name"]] for r in rows])
    E = np.array([r["E"] for r in rows]) / 0.7
    X = np.array([r["dx"] for r in rows]) / 15.0
    D = np.array([r["D"] for r in rows])
    S = np.array([r["D_err"] for r in rows])
    nc = len(names)

    def model(p):
        A = np.exp(p[:nc])[ci]
        beta = p[nc:2 * nc][ci] if beta_per_cloud else p[nc]
        gam = fix_gamma if fix_gamma is not None else p[-1]
        return A * E ** (2 * gam) * X ** (2 * beta)

    p0 = np.r_[np.log(np.clip([np.mean(D[ci == i]) for i in range(nc)], 1e-3, None)),
               np.full(nc if beta_per_cloud else 1, 0.4), ([] if fix_gamma is not None else [1.0])]
    res = least_squares(lambda p: (model(p) - D) / S, p0)
    J = res.jac
    chi2 = float(np.sum(res.fun ** 2))
    dof = len(D) - len(p0)
    cov = np.linalg.pinv(J.T @ J) * max(chi2 / dof, 1.0)
    err = np.sqrt(np.diag(cov))
    out = {"chi2": chi2, "dof": dof, "n_cells": int(len(D))}
    if beta_per_cloud:
        out["beta"] = {n: [float(res.x[nc + i]), float(err[nc + i])] for n, i in idx.items()}
    else:
        out["beta"], out["beta_err"] = float(res.x[nc]), float(err[nc])
    if fix_gamma is None:
        out["gamma"], out["gamma_err"] = float(res.x[-1]), float(err[-1])
    out["A"] = {n: float(np.exp(res.x[i])) for n, i in idx.items()}
    return out


def fit_groups(rows, floor=False):
    """D = A_(облако, бин E) · [(Δx/15)^(2β) + f]: амплитуда своя у каждого бина E, закон по E не нужен."""
    g = [(r["name"], r["e_bin"]) for r in rows]
    ug = sorted(set(g))
    gi = np.array([ug.index(x) for x in g])
    dx = np.array([r["dx"] for r in rows])
    D = np.array([r["D"] for r in rows])
    e = np.array([r["D_err"] for r in rows])
    k = len(ug)

    def res(p):
        return (np.exp(p[gi]) * ((dx / 15) ** (2 * p[k]) + (p[k + 1] if floor else 0.0)) - D) / e
    p0 = np.r_[np.full(k, np.log(0.3)), 0.6] if not floor else np.r_[np.full(k, np.log(0.3)), 0.6, 0.0]
    lo = np.r_[np.full(k, -10.0), -2.0] if not floor else np.r_[np.full(k, -10.0), -2.0, -0.9]
    hi = np.r_[np.full(k, 5.0), 3.0] if not floor else np.r_[np.full(k, 5.0), 3.0, 5.0]
    r = least_squares(res, p0, bounds=(lo, hi))
    chi = float((r.fun ** 2).sum())
    dof = len(D) - len(p0)
    err = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)) * max(chi / dof, 1.0))
    out = {"beta": float(r.x[k]), "beta_err": float(err[k]), "chi2": chi, "dof": dof, "groups": len(ug)}
    out["A"] = {f"{n}|{e}": float(np.exp(r.x[i])) for i, (n, e) in enumerate(ug)}
    if floor:
        out["floor"], out["floor_err"] = float(r.x[k + 1]), float(err[k + 1])
    return out


def tests():
    """Проверки на прочность; пишет dx_fit_tests.json."""
    names = list(CLOUD)
    out = {}

    def run(label, **kw):
        rows = []
        for n in names:
            rows += cells(n, **kw)
        f = fit(rows, names)
        out[label] = {k: f[k] for k in ("beta", "beta_err", "gamma", "gamma_err", "chi2", "dof")}
        print(f"{label:28s} beta {f['beta']:.3f} ± {f['beta_err']:.3f}  gamma {f['gamma']:.2f}  chi2 {f['chi2']:.1f}/{f['dof']}", flush=True)
        return rows

    for c in (5.0, 12.0):
        run(f"clip {c:g}", clip=c)
    run("MAD (old estimator)", est="mad")
    run("stars 400-900 pc", dist=(400, 900))
    run("stars 900-1800 pc", dist=(900, 1800))
    run("stars > 1800 pc", dist=(1800, 1e5))
    # движение облака: правильное против нуля (Δx = собственное движение звезды) и против повёрнутого на 90° и 180°
    run("cloud pm = 0", pm_cloud=(0.0, 0.0))
    import math
    for ang in (90, 180):
        rows = []
        for n in names:
            (px, py), _ = CLOUD[n]
            r = math.radians(ang)
            rows += cells(n, pm_cloud=(px * math.cos(r) - py * math.sin(r), px * math.sin(r) + py * math.cos(r)))
        f = fit(rows, names)
        out[f"cloud pm rotated {ang}"] = {k: f[k] for k in ("beta", "beta_err", "gamma", "gamma_err", "chi2", "dof")}
        print(f"cloud pm rotated {ang:3d}         beta {f['beta']:.3f} ± {f['beta_err']:.3f}  chi2 {f['chi2']:.1f}/{f['dof']}", flush=True)
    # контрольное поле без пыли: Δx «как для» каждого облака
    ctrl = {}
    for n in names:
        try:
            c = cells("ctrl_hilat", cloud=n)
        except (IndexError, ValueError):  # с картой в поле без пыли нет звёзд «за облаком»
            c = []
        ctrl[n] = c
        print("ctrl as", n, " ".join(f"[dx{r['dx']:.1f} D{r['D']:.3f}±{r['D_err']:.3f}]" for r in c), flush=True)
    out["control_cells"] = ctrl
    json.dump(out, open(OUT / f"dx_fit_tests{SUFFIX}.json", "w"), indent=1)


if __name__ == "__main__" and ARGS == ["tests"]:
    tests()
elif __name__ == "__main__":
    names = list(CLOUD)
    rows = []
    for n in names:
        c = cells(n)
        rows += c
        print(n, " ".join(f"[E{r['E']:.2f} dx{r['dx']:.1f} D{r['D']:.3f}±{r['D_err']:.3f}]" for r in c), flush=True)
    res = {"cells": rows,
           "fit_all": fit(rows, names),
           "fit_gamma1": fit(rows, names, fix_gamma=1.0),
           "fit_no_orion": fit([r for r in rows if r["name"] != "orionA"], [n for n in names if n != "orionA"]),
           "fit_beta_per_cloud": fit(rows, names, fix_gamma=1.0, beta_per_cloud=True),
           "fit_groups": fit_groups(rows), "fit_groups_floor": fit_groups(rows, floor=True)}
    for k in ("fit_all", "fit_gamma1", "fit_no_orion"):
        f = res[k]
        print(k, f"beta {f['beta']:.3f} ± {f['beta_err']:.3f}", f"gamma {f.get('gamma', 1):.2f} ± {f.get('gamma_err', 0):.2f}",
              f"chi2 {f['chi2']:.1f}/{f['dof']}")
    print({n: [round(v, 2) for v in b] for n, b in res["fit_beta_per_cloud"]["beta"].items()})
    for k in ("fit_groups", "fit_groups_floor"):
        print(k, {q: round(v, 3) if isinstance(v, float) else v for q, v in res[k].items()})
    json.dump(res, open(OUT / f"dx_fit{SUFFIX}.json", "w"), indent=1)
