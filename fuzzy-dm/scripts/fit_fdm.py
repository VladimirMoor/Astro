"""Подгонка Джинса по отдельным звёздам: лучевые скорости + собственные движения Gaia DR4 (R и T на небе).

Модели тёмной материи (jeans.py): nfw, zhao (наклон gamma свободен: ядро/пик), fdm (солитон Schive+2014 + NFW,
r_c свободен, alpha = r_t/r_c в [2, 4]). Звёзды: Плуммер с массой M_* (McConnachie 2012). Анизотропия beta(r).
Расстояние: множитель s ~ N(1, 0.05) масштабирует R звёзд, R_h и перевод PM -> км/с.

Режимы:
  baseline GAL          — максимум правдоподобия для nfw и zhao
  profile GAL [m22...]  — профиль правдоподобия по массе бозона: при каждой m22 максимум по остальным параметрам
Результаты: results/fits/<GAL>_<режим>.json
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.optimize import differential_evolution, minimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import jeans as J  # noqa: E402
from galaxies import GAL  # noqa: E402

MSTAR = {"Fornax": 2.0e7, "Sculptor": 2.3e6, "Draco": 2.9e5, "UrsaMinor": 2.9e5}  # McConnachie 2012
CORR_A2 = 5.0e-6  # (мсд/год)^2, коррелированные систематики PM (del Pino+2026)
K4 = 4.740470
M22_GRID = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0, 300.0]

# границы параметров: общие + по модели
import os  # noqa: E402
BETA0_MIN = float(os.environ.get("BETA0_MIN", "-1.0"))  # проверка: шире диапазон центральной анизотропии
FIT_TAG = os.environ.get("FIT_TAG", "")
DIST_SIG = float(os.environ.get("DIST_SIG", "0.05"))  # априорная относительная ошибка расстояния
SEED = int(os.environ.get("SEED", "0"))  # затравка глобального поиска (проверка численного шума профиля)
COMMON = [("beta0", BETA0_MIN, 0.0), ("binf", -1.0, 0.95), ("lra", 1.0, 4.0), ("s", 0.85, 1.15)]
MODELS = {
    "nfw": [("lrhos", -4.0, 2.0), ("lrs", 2.0, 4.5)],
    "zhao": [("lrhos", -4.0, 3.0), ("lrs", 1.5, 4.5), ("gamma", 0.0, 1.5)],
    "fdm": [("lrc", 1.0, 3.7), ("lrs", 2.0, 4.5), ("alpha", 2.0, 4.0)],  # m22 фиксируется снаружи
}


class Galaxy:
    def __init__(self, name, use_pm=True):
        self.use_pm = use_pm
        self.name, self.g = name, GAL[name]
        d = dict(np.load(ROOT / "results" / "stars" / f"{name}.npz"))
        self.d = d
        self.Mstar = MSTAR[name]
        Rall = np.concatenate([d["pm_R"], d["los_R"]])
        self.Rgrid0 = np.logspace(np.log10(max(Rall.min(), 2.0)), np.log10(Rall.max() * 1.2), 28)
        self.ln_pm_f = np.log(d["pm_f"]), np.log1p(-d["pm_f"])
        self.ln_los_f = np.log(d["los_f"]), np.log1p(-d["los_f"])
        self.eps = d["pm_eps"][0]

    def sigmas(self, kind, p, m22=None):
        s = p["s"]
        a = self.g["Rh"] * s
        if kind == "nfw":
            dm = dict(kind="nfw", rhos=10 ** p["lrhos"], rs=10 ** p["lrs"])
        elif kind == "zhao":
            dm = dict(kind="zhao", rhos=10 ** p["lrhos"], rs=10 ** p["lrs"], gamma=p["gamma"])
        else:
            dm = dict(kind="fdm", m22=m22, rc=10 ** p["lrc"], rs=10 ** p["lrs"], alpha=p["alpha"])
        Mt = J.mass_profile(dm) + J.plummer_M(J.R_GRID, a, self.Mstar)
        Rg = self.Rgrid0 * s
        sg = J.project(Mt, a, (p["beta0"], p["binf"], 10 ** p["lra"]), Rg)
        return Rg, sg, Mt

    def lnlike(self, kind, p, m22=None):
        strict = kind == "fdm_strict"
        kind = "fdm" if strict else kind
        Rg, sg, Mt = self.sigmas(kind, p, m22)
        if not np.all(np.isfinite(sg)):
            return -np.inf
        lp = core_halo_prior(Mt - J.plummer_M(J.R_GRID, self.g["Rh"] * p["s"], self.Mstar), m22, p["lrc"]) \
            if strict else 0.0
        d, s = self.d, p["s"]
        lR = np.log(Rg)
        # лучевые скорости
        sl = np.interp(np.log(d["los_R"] * s), lR, sg[0])
        v2 = sl ** 2 + d["los_e"] ** 2
        lm = -0.5 * d["los_v"] ** 2 / v2 - 0.5 * np.log(2 * np.pi * v2)
        L1 = np.sum(np.logaddexp(self.ln_los_f[0] + lm, self.ln_los_f[1] + d["los_lf"]))
        prior_s = -0.5 * ((s - 1) / DIST_SIG) ** 2
        if not self.use_pm:
            return L1 + prior_s + lp
        # собственные движения: км/с -> мсд/год на расстоянии D*s
        conv = 1.0 / (K4 * self.g["D"] * s)
        sR = np.interp(np.log(d["pm_R"] * s), lR, sg[1]) * conv
        sT = np.interp(np.log(d["pm_R"] * s), lR, sg[2]) * conv
        x, C = d["pm_x"], d["pm_C"]

        def lng(k):
            a11 = k * C[:, 0, 0] + sR ** 2 + CORR_A2
            a22 = k * C[:, 1, 1] + sT ** 2 + CORR_A2
            a12 = k * C[:, 0, 1]
            det = a11 * a22 - a12 ** 2
            q = (a22 * x[:, 0] ** 2 - 2 * a12 * x[:, 0] * x[:, 1] + a11 * x[:, 1] ** 2) / det
            return -0.5 * q - 0.5 * np.log(det) - np.log(2 * np.pi)
        lm = lng(1.0)
        if self.eps > 0:
            lm = np.logaddexp(np.log1p(-self.eps) + lm, np.log(self.eps) + lng(9.0))
        L2 = np.sum(np.logaddexp(self.ln_pm_f[0] + lm, self.ln_pm_f[1] + d["pm_lf"]))
        prior_s = -0.5 * ((s - 1) / DIST_SIG) ** 2
        return L1 + L2 + prior_s + lp


RHO_CRIT = 1.36e-7  # Msun/пк^3 (h = 0.7)
CORE_HALO_SCATTER = 0.3  # dex


def m200(Mdm):
    """M200 (200 rho_crit) по накопленной массе ТМ на R_GRID."""
    mean = 3 * Mdm / (4 * np.pi * J.R_GRID ** 3)
    i = np.flatnonzero(mean < 200 * RHO_CRIT)
    if len(i) == 0:
        return Mdm[-1]
    k = max(i[0], 1)
    return float(np.exp(np.interp(np.log(200 * RHO_CRIT), np.log(mean[[k, k - 1]]), np.log(Mdm[[k, k - 1]]))))


def core_halo_prior(Mdm, m22, lrc):
    """Связь ядро-гало Schive+2014 (z=0): r_c = 1.6 кпк / m22 * (M_h / 1e9)^(-1/3), разброс CORE_HALO_SCATTER dex."""
    rc_sh = 1600.0 / m22 * (m200(Mdm) / 1e9) ** (-1 / 3)
    return -0.5 * ((lrc - np.log10(rc_sh)) / CORE_HALO_SCATTER) ** 2


def names(kind):
    kind = "fdm" if kind == "fdm_strict" else kind
    return [n for n, _, _ in MODELS[kind]] + [n for n, _, _ in COMMON]


def bounds(kind):
    kind = "fdm" if kind == "fdm_strict" else kind
    return [(lo, hi) for _, lo, hi in MODELS[kind]] + [(lo, hi) for _, lo, hi in COMMON]


def best(gal, kind, m22=None, seed=None, maxiter=30, x0=None):
    """Глобальный поиск (дифф. эволюция) + Нелдер-Мид из его лучшей точки и из тёплого старта x0."""
    nm, bd = names(kind), bounds(kind)
    lo, hi = np.array(bd).T

    def f(v):
        if np.any(v < lo) or np.any(v > hi):
            return 1e30
        r = -gal.lnlike(kind, dict(zip(nm, v)), m22)
        return r if np.isfinite(r) else 1e30
    r = differential_evolution(f, bd, seed=SEED if seed is None else seed, maxiter=maxiter, popsize=10, tol=1e-7, polish=False,
                               init="sobol", updating="immediate")
    cands = [(r.fun, r.x)]
    starts = [r.x] + ([np.clip(np.asarray(x0, float), lo, hi)] if x0 is not None else [])
    nfev = r.nfev
    for st in starts:
        for _ in range(2):  # перезапуск Нелдера-Мида
            r2 = minimize(f, st, method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-4, fatol=1e-3))
            nfev += r2.nfev
            st = r2.x
            cands.append((r2.fun, r2.x))
    fun, x = min(cands, key=lambda c: c[0])
    return dict(lnL=float(-fun), params=dict(zip(nm, map(float, x))), nfev=int(nfev))


def summary(gal, kind, p, m22=None):
    """Профиль плотности и дисперсий лучшей модели (для фигур)."""
    Rg, sg, Mt = gal.sigmas(kind, p, m22)
    r = J.R_GRID
    M = Mt - J.plummer_M(r, gal.g["Rh"] * p["s"], gal.Mstar)
    rho = np.gradient(M, r) / (4 * np.pi * r ** 2)
    sel = (r > 5) & (r < 5000)
    return dict(R=Rg.tolist(), s_los=sg[0].tolist(), s_R=sg[1].tolist(), s_T=sg[2].tolist(),
                r=r[sel][::5].tolist(), rho=rho[sel][::5].tolist(), Mdm=M[sel][::5].tolist())


def main():
    mode, name = sys.argv[1], sys.argv[2]
    los_only = mode.endswith("_los")  # контроль: без собственных движений
    mode = mode[:-4] if los_only else mode
    gal = Galaxy(name, use_pm=not los_only)
    suffix = ("_los" if los_only else "") + FIT_TAG
    od = ROOT / "results" / "fits"
    od.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    if mode == "baseline":
        out = {}
        for kind in ("nfw", "zhao"):
            r = best(gal, kind)
            r["summary"] = summary(gal, kind, r["params"])
            out[kind] = r
            print(f"{name} {kind}: lnL={r['lnL']:.2f} {r['params']}  ({time.time() - t0:.0f} s)", flush=True)
        (od / f"{name}_baseline{suffix}.json").write_text(json.dumps(out))
    elif mode in ("profile", "profile_strict"):
        kind = "fdm_strict" if mode == "profile_strict" else "fdm"
        grid = [float(v) for v in sys.argv[3:]] or M22_GRID
        path = od / f"{name}_{mode}{suffix}.json"
        out = json.loads(path.read_text()) if path.exists() else {}
        x0 = None
        for m22 in sorted(grid, reverse=True):  # от тяжёлых (почти NFW) к лёгким, с тёплым стартом
            key = f"{m22:g}"
            if key in out:
                x0 = [out[key]["params"][n] for n in names("fdm")]
                continue
            r = best(gal, kind, m22, x0=x0)
            x0 = [r["params"][n] for n in names("fdm")]
            r["summary"] = summary(gal, "fdm", r["params"], m22)
            out[key] = r
            p = r["params"]
            print(f"{name} m22={m22:g}: lnL={r['lnL']:.2f} rc={10 ** p['lrc']:.0f} pc rs={10 ** p['lrs']:.0f} "
                  f"alpha={p['alpha']:.2f} b0={p['beta0']:.2f} binf={p['binf']:.2f} s={p['s']:.3f} "
                  f"({time.time() - t0:.0f} s)", flush=True)
            path.write_text(json.dumps(out))


if __name__ == "__main__":
    main()
