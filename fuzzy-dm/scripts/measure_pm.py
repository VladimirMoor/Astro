"""Внутренняя дисперсия собственных движений сфероидальных карликов по Gaia DR4: глобальная и по кольцам.

Шаги:
1. Качество астрометрии (как в del Pino+2026, разд. 2.3): RUWE<1.4, astrometric_gof_al<3, >=8 периодов видимости,
   ipd_gof_harmonic_amplitude<2; ошибки PM < ERR_MAX; параллакс совместим с расстоянием; не квазар/галактика по DSC.
2. Диаграмма цвет-величина: оставляем клетки (BP-RP, G), где звёзд с PM у системного в центре галактики
   в >= CMD_RATIO раз больше, чем звёзд поля на ту же площадь (поле — внешнее кольцо).
3. Перспектива: из системного движения (PM + v_los) считаем видимый PM каждой звезды и вычитаем его.
4. Ошибки: ковариация Gaia × K_ERR^2 + S0^2 (калибровка по квазарам del Pino+2026, прил. C.1).
5. Смесь: члены — гауссиана с внутренней дисперсией sigma_R, sigma_T (+ ошибки); поле — широкая гауссиана,
   подогнанная по звёздам далеко от системного PM. Подгонка в эллиптических кольцах равного числа звёзд.

Запуск: <python с emcee> scripts/measure_pm.py [галактики] [--k K] [--s0 S0] [--nann N] [--tag TAG]
"""
import argparse
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import minimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from galaxies import DELPINO, GAL  # noqa: E402

K4 = 4.740470  # км/с на (мсд/год · кпк)
VLOS = {"Fornax": 55.3, "Sculptor": 111.4, "Draco": -291.0, "UrsaMinor": -246.9}  # McConnachie 2012
ERR_MAX = 0.12  # мсд/год, ~5 sigma_mu, как N_PM у del Pino+
CMD_RATIO = 5.0
FREE_ERR = True  # подгонять масштаб ошибок f(G) и долю eps по всей галактике, затем фиксировать в кольцах
CORR_A2 = 5.0e-6  # (мсд/год)^2: принятая del Pino+ амплитуда коррелированных ошибок (5 мксд^2/год^2)


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    n = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
    e = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    N = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1)
    return n, e, N


def geometry(s, g):
    n, e, N = unit(s["ra"], s["dec"])
    n0, e0, N0 = unit(np.array(g["ra"]), np.array(g["dec"]))
    c = n @ n0
    xi, eta = (n @ e0) / c, (n @ N0) / c  # гномоническая проекция, радианы
    pa = np.radians(g["pa"])
    xm = xi * np.sin(pa) + eta * np.cos(pa)
    ym = xi * np.cos(pa) - eta * np.sin(pa)
    Rell = np.sqrt(xm ** 2 * (1 - g["ell"]) + ym ** 2 / (1 - g["ell"])) * g["D"] * 1e3  # пк, циркуляризованный
    u = n * c[:, None] - n0[None, :]  # направление «от центра» в касательной плоскости звезды
    u /= np.linalg.norm(u, axis=1)[:, None] + 1e-30
    uE, uN = np.sum(u * e, 1), np.sum(u * N, 1)
    return dict(n=n, e=e, N=N, n0=n0, e0=e0, N0=N0, Rpc=Rell, uE=uE, uN=uN, rad=np.degrees(np.hypot(xi, eta)))


def perspective(geo, pm0, vlos, D):
    """Видимый PM (мсд/год) каждой звезды от общего 3D-движения галактики (звёзды на расстоянии D)."""
    V = vlos * geo["n0"] + K4 * D * (pm0[0] * geo["e0"] + pm0[1] * geo["N0"])
    return (geo["e"] @ V) / (K4 * D), (geo["N"] @ V) / (K4 * D)


def load(name, k_err, s0):
    g = GAL[name]
    s = dict(np.load(ROOT / "data" / "dr4" / f"{name}.npz", allow_pickle=True))
    ok = (s["astrometric_params"] >= 5) & np.isfinite(s["pmra"]) & np.isfinite(s["bp_rp"])
    ok &= (s["ruwe"] < 1.4) & (s["astrometric_gof_al"] < 3) & (s["visibility_periods_used"] >= 8)
    ok &= (s["ipd_gof_harmonic_amplitude"] < 2)
    ok &= np.maximum(s["pmra_error"], s["pmdec_error"]) < ERR_MAX
    ok &= np.abs(s["parallax"] - 1.0 / g["D"]) < 3 * s["parallax_error"] + 0.02
    q = np.nan_to_num(s["classprob_dsc_combmod_quasar"].astype(float)) + \
        np.nan_to_num(s["classprob_dsc_combmod_galaxy"].astype(float))
    ok &= q < 0.5
    s = {k: v[ok] for k, v in s.items()}
    geo = geometry(s, g)
    # ковариация ошибок в (alpha*, delta), мсд/год
    sa, sd, r = s["pmra_error"] * k_err, s["pmdec_error"] * k_err, s["pmra_pmdec_corr"]
    C = np.zeros((len(sa), 2, 2))
    C[:, 0, 0] = sa ** 2 + s0 ** 2
    C[:, 1, 1] = sd ** 2 + s0 ** 2
    C[:, 0, 1] = C[:, 1, 0] = r * sa * sd
    return g, s, geo, C


def systemic_pm(s, geo, g, C):
    """Системный PM по звёздам внутри 2 R_h: итеративное взвешенное среднее с отсечением."""
    m = geo["Rpc"] < 2 * g["Rh"]
    pm = np.c_[s["pmra"], s["pmdec"]][m]
    mu = np.median(pm, 0)
    for _ in range(8):
        d = pm - mu
        keep = np.hypot(*d.T) < 0.3
        w = 1 / (C[m][keep, 0, 0] + C[m][keep, 1, 1] + 2 * 0.03 ** 2)
        mu = np.sum(pm[keep] * w[:, None], 0) / w.sum()
    return mu


def cmd_mask(s, geo, g, dpm):
    """Клетки CMD с избытком звёзд галактики над полем (поле — звёзды дальше 0.8 r_sel)."""
    G, c = s["phot_g_mean_mag"], s["bp_rp"]
    bg, bc = np.arange(15.0, 21.6, 0.25), np.arange(-0.6, 2.81, 0.1)
    near = np.hypot(*dpm.T) < 0.25
    inner = (geo["Rpc"] < 2 * g["Rh"]) & near
    outer = geo["rad"] > 0.8 * g["r_sel"]
    a_in = np.pi * (2 * g["Rh"] / (g["D"] * 1e3)) ** 2 * np.sqrt(1 - g["ell"]) / np.sqrt(1 - g["ell"])
    a_out = np.pi * (np.radians(g["r_sel"]) ** 2 - np.radians(0.8 * g["r_sel"]) ** 2)
    Hin, _, _ = np.histogram2d(G[inner], c[inner], [bg, bc])
    Hout, _, _ = np.histogram2d(G[outer], c[outer], [bg, bc])
    from scipy.ndimage import uniform_filter
    Hin, Hout = uniform_filter(Hin, 3) * 9, uniform_filter(Hout, 3) * 9
    good = Hin / a_in > CMD_RATIO * (Hout + 1.0) / a_out
    ig = np.clip(np.digitize(G, bg) - 1, 0, len(bg) - 2)
    ic = np.clip(np.digitize(c, bc) - 1, 0, len(bc) - 2)
    inside = (G >= bg[0]) & (G < bg[-1]) & (c >= bc[0]) & (c < bc[-1])
    return inside & good[ig, ic]


def to_RT(v, geo):
    """(alpha*, delta) -> (радиальная, тангенциальная) компоненты."""
    uE, uN = geo["uE"], geo["uN"]
    return np.c_[uE * v[:, 0] + uN * v[:, 1], -uN * v[:, 0] + uE * v[:, 1]]


def cov_RT(C, geo):
    uE, uN = geo["uE"], geo["uN"]
    Rm = np.stack([np.stack([uE, uN], -1), np.stack([-uN, uE], -1)], 1)  # (n,2,2)
    return Rm @ C @ np.transpose(Rm, (0, 2, 1))


def _lngauss(d, S):
    det = S[:, 0, 0] * S[:, 1, 1] - S[:, 0, 1] ** 2
    q = (S[:, 1, 1] * d[:, 0] ** 2 - 2 * S[:, 0, 1] * d[:, 0] * d[:, 1] + S[:, 0, 0] * d[:, 1] ** 2) / det
    return -0.5 * q - 0.5 * np.log(det) - np.log(2 * np.pi)


def lnlike_mix(p, x, Cx, field, Gm=None, errp=None):
    """p = (f, mR, mT, ln sR, ln sT[, ln f0, f1, eps]). Масштаб ошибок f(G) = exp(ln f0) * (1 + f1 (G - 19));
    доля eps членов имеет ошибки втрое больше (как у del Pino+2026)."""
    f, mR, mT, lsR, lsT = p[:5]
    if not (0 < f < 1) or not (-9 < lsR < -1) or not (-9 < lsT < -1):
        return -np.inf
    if len(p) > 5:
        lf0, f1, eps = p[5:]
    elif errp is not None:
        lf0, f1, eps = errp
    else:
        lf0, f1, eps = 0.0, 0.0, 0.0
    if not (-0.5 < lf0 < 0.7) or not (-0.5 < f1 < 1.0) or not (0 <= eps < 0.3):
        return -np.inf
    sc = np.exp(lf0) * (1 + f1 * (Gm - 19.0)) if Gm is not None else np.full(len(x), np.exp(lf0))
    if np.any(sc <= 0.3):
        return -np.inf
    d = x - np.array([mR, mT])
    Sint = np.diag([np.exp(2 * lsR), np.exp(2 * lsT)])[None]
    S1 = Cx * (sc ** 2)[:, None, None] + Sint
    lm = _lngauss(d, S1)
    if eps > 0:
        S3 = Cx * (9 * sc ** 2)[:, None, None] + Sint
        lm = np.logaddexp(np.log1p(-eps) + lm, np.log(eps) + _lngauss(d, S3))
    return np.sum(np.logaddexp(np.log(f) + lm, np.log(1 - f) + field))


def field_density(x_all, Cx, keep_far):
    """Широкая гауссиана поля в PM-пространстве (по звёздам далеко от системного), лог-плотность в точках x_all."""
    xf = x_all[keep_far]
    mu = np.median(xf, 0)
    cov = np.cov((xf - mu).T)
    S = cov[None] + Cx
    d = x_all - mu
    det = S[:, 0, 0] * S[:, 1, 1] - S[:, 0, 1] ** 2
    q = (S[:, 1, 1] * d[:, 0] ** 2 - 2 * S[:, 0, 1] * d[:, 0] * d[:, 1] + S[:, 0, 0] * d[:, 1] ** 2) / det
    return -0.5 * q - 0.5 * np.log(det) - np.log(2 * np.pi)


def fit_group(x, Cx, lf, Gm=None, errp=None, free_err=False, nwalk=32, nstep=1500, seed=1, slope=True):
    import emcee
    nd = (8 if slope else 7) if free_err else 5
    if free_err and not slope:  # постоянный масштаб ошибок: f1 = 0
        fun = lambda p: lnlike_mix(np.r_[p[:6], 0.0, p[6]], x, Cx, lf, Gm, errp)
    else:
        fun = lambda p: lnlike_mix(p, x, Cx, lf, Gm, errp)
    p0 = np.array([0.9, 0.0, 0.0, np.log(0.02), np.log(0.02)] +
                  (([0.05, 0.1] if slope else [0.05]) + [0.01] if free_err else []))
    r = minimize(lambda p: -fun(p), p0, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-6, fatol=1e-5))
    rng = np.random.default_rng(seed)
    start = r.x + 1e-3 * rng.standard_normal((nwalk, nd))
    start[:, 0] = np.clip(start[:, 0], 0.01, 0.999)
    if free_err:
        start[:, -1] = np.abs(start[:, -1])
    sam = emcee.EnsembleSampler(nwalk, nd, fun)
    sam.run_mcmc(start, nstep, progress=False)
    ch = sam.get_chain(discard=nstep // 3, flat=True)
    sR2 = np.exp(2 * ch[:, 3]) - CORR_A2  # вычитаем коррелированные систематики (их принятая амплитуда)
    sT2 = np.exp(2 * ch[:, 4]) - CORR_A2
    sR, sT = np.sqrt(np.clip(sR2, 0, None)) * 1e3, np.sqrt(np.clip(sT2, 0, None)) * 1e3  # мкс/год
    pc = lambda a: [float(np.percentile(a, 50)), float(np.percentile(a, 16)), float(np.percentile(a, 84))]
    out = dict(n=int(len(x)), f=pc(ch[:, 0]), mR_uas=pc(ch[:, 1] * 1e3), mT_uas=pc(ch[:, 2] * 1e3),
               sR_uas=pc(sR), sT_uas=pc(sT), sR_samples=sR[::20].tolist(), sT_samples=sT[::20].tolist())
    if free_err:
        f1 = ch[:, 6] if slope else np.zeros(len(ch))
        out.update(err_f0=pc(np.exp(ch[:, 5])), err_f1=pc(f1), err_eps=pc(ch[:, -1]),
                   errp_median=[float(np.median(ch[:, 5])), float(np.median(f1)), float(np.median(ch[:, -1]))])
    return out


def run(name, k_err, s0, nann, tag):
    g, s, geo, C = load(name, k_err, s0)
    pm_obs = np.c_[s["pmra"], s["pmdec"]]
    pm0 = systemic_pm(s, geo, g, C)
    for _ in range(2):  # системный PM после снятия перспективы
        pa, pd = perspective(geo, pm0, VLOS[name], g["D"])
        res = pm_obs - np.c_[pa, pd] + pm0
        pm0 = systemic_pm({"pmra": res[:, 0], "pmdec": res[:, 1]}, geo, g, C)
    pa, pd = perspective(geo, pm0, VLOS[name], g["D"])
    dpm = pm_obs - np.c_[pa, pd]  # остаток относительно общего движения
    cm = cmd_mask(s, geo, g, dpm)
    rmax = 0.8 * g["r_sel"]
    use = cm & (geo["rad"] < rmax)
    x = to_RT(dpm[use], {k: v[use] for k, v in geo.items() if k in ("uE", "uN")})
    Cx = cov_RT(C[use], {k: v[use] for k, v in geo.items() if k in ("uE", "uN")})
    far = np.hypot(*x.T) > 0.5
    lf = field_density(x, Cx, far)
    R = geo["Rpc"][use]
    G = s["phot_g_mean_mag"][use]
    out = dict(galaxy=name, k_err=k_err, s0=s0, pm0=pm0.tolist(), n_quality=int(len(s["ra"])), n_cmd=int(use.sum()),
               n_far=int(far.sum()), G_median=float(np.median(G)), delpino=DELPINO[name])
    out["global"] = fit_group(x, Cx, lf, G, free_err=FREE_ERR, slope=ERR_SLOPE)
    out["err_slope"] = ERR_SLOPE
    errp = out["global"].get("errp_median")
    # кольца равного числа звёзд с PM у системного (вероятные члены)
    memb = ~far
    edges = np.percentile(R[memb], np.linspace(0, 100, nann + 1))
    edges[0], edges[-1] = 0.0, R.max() + 1
    out["annuli"] = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (R >= a) & (R < b)
        rr = fit_group(x[m], Cx[m], lf[m], G[m], errp=errp)
        rr.update(R_lo=float(a), R_hi=float(b), R_med=float(np.median(R[m & memb])))
        out["annuli"].append(rr)
        print(f"  {name} R {a:6.0f}-{b:6.0f} pc (med {rr['R_med']:5.0f}) n={rr['n']:5d} f={rr['f'][0]:.3f} "
              f"sR={rr['sR_uas'][0]:5.1f}+{rr['sR_uas'][2]-rr['sR_uas'][0]:.1f}-{rr['sR_uas'][0]-rr['sR_uas'][1]:.1f} "
              f"sT={rr['sT_uas'][0]:5.1f}+{rr['sT_uas'][2]-rr['sT_uas'][0]:.1f}-{rr['sT_uas'][0]-rr['sT_uas'][1]:.1f} "
              f"mT={rr['mT_uas'][0]:5.1f} uas/yr", flush=True)
    gl = out["global"]
    if FREE_ERR:
        print(f"  error scale f0={gl['err_f0'][0]:.3f} f1={gl['err_f1'][0]:.3f}/mag eps={gl['err_eps'][0]:.3f}", flush=True)
    print(f"{name}: N_quality={out['n_quality']} N_cmd={out['n_cmd']} pm0={pm0.round(4)} GLOBAL sR={gl['sR_uas'][0]:.1f} "
          f"[{gl['sR_uas'][1]:.1f},{gl['sR_uas'][2]:.1f}] sT={gl['sT_uas'][0]:.1f} [{gl['sT_uas'][1]:.1f},{gl['sT_uas'][2]:.1f}]"
          f"  | del Pino: sR={DELPINO[name]['R_uas']} sT={DELPINO[name]['T_uas']}", flush=True)
    od = ROOT / "results" / "pm"
    od.mkdir(parents=True, exist_ok=True)
    (od / f"{name}{tag}.json").write_text(json.dumps(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("gal", nargs="*", default=list(GAL))
    ap.add_argument("--k", type=float, default=1.057)
    ap.add_argument("--s0", type=float, default=0.0043)
    ap.add_argument("--nann", type=int, default=0)
    ap.add_argument("--tag", default="")
    ap.add_argument("--fixed-err", action="store_true")
    ap.add_argument("--slope", action="store_true", help="масштаб ошибок с линейной зависимостью от G")
    a = ap.parse_args()
    FREE_ERR = not a.fixed_err
    ERR_SLOPE = a.slope
    for n in a.gal:
        nann = a.nann or {"Fornax": 5, "Sculptor": 5, "Draco": 2, "UrsaMinor": 2}[n]
        run(n, a.k, a.s0, nann, a.tag)
