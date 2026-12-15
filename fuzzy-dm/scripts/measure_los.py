"""Профили дисперсии лучевых скоростей по литературным каталогам отдельных звёзд.

Fornax, Sculptor: Walker+2009 (J/AJ/137/3100, MMFS); Draco, Ursa Minor: Walker+2023 (J/ApJS/268/19, Hectochelle,
средние по наблюдениям; опорный каталог del Pino+2026). Без пульсирующих и переменных по скорости звёзд.
Перспектива: из 3D-движения галактики (системный PM из measure_pm + v_sys) вычитается проекция на луч зрения каждой
звезды. Смесь в кольцах: члены N(v0, s^2 + e^2) + поле Галактики (широкая гауссиана, подогнанная глобально).

Запуск: <python> scripts/measure_los.py
"""
import json
import pathlib
import sys

import numpy as np
from scipy.optimize import minimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from galaxies import GAL  # noqa: E402
from measure_pm import K4, VLOS, geometry, unit  # noqa: E402

RAW = ROOT / "data" / "raw" / "vizier"
NANN = {"Fornax": 8, "Sculptor": 8, "Draco": 5, "UrsaMinor": 4}


def read_tsv(path):
    lines = [l for l in path.read_text().splitlines() if l and not l.startswith("#")]
    head = lines[0].split("\t")
    rows = [l.split("\t") for l in lines[3:]]
    return {h.strip(): np.array([r[i].strip() if i < len(r) else "" for r in rows]) for i, h in enumerate(head)}


def num(a):
    out = np.full(len(a), np.nan)
    for i, x in enumerate(a):
        try:
            out[i] = float(x)
        except ValueError:
            pass
    return out


def sexa(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


def load(name):
    if name in ("Fornax", "Sculptor"):
        pre = {"Fornax": "For", "Sculptor": "Scl"}[name]
        t = read_tsv(RAW / "w09_stars.tsv")
        m = np.array([x.startswith(pre + "-") for x in t["Target"]])
        ids = t["Target"][m]
        ra, dec = sexa(t["RAJ2000"][m], t["DEJ2000"][m])
        o = read_tsv(RAW / "w09_obs.tsv")
        hv, ehv = num(o["HV"]), num(o["e_HV"])
        v, e, var = np.full(len(ids), np.nan), np.full(len(ids), np.nan), np.zeros(len(ids), bool)
        pos = {k: i for i, k in enumerate(ids)}
        from collections import defaultdict
        acc = defaultdict(list)
        for tg, a, b in zip(o["Target"], hv, ehv):
            if tg in pos and np.isfinite(a) and np.isfinite(b) and b > 0:
                acc[pos[tg]].append((a, b))
        from scipy.stats import chi2
        for i, lst in acc.items():
            a, b = np.array(lst).T
            w = 1 / b ** 2
            v[i], e[i] = np.sum(w * a) / w.sum(), 1 / np.sqrt(w.sum())
            if len(a) > 1:  # переменные по скорости (двойные): chi^2 относительно среднего, p < 0.001
                var[i] = chi2.sf(np.sum(w * (a - v[i]) ** 2), len(a) - 1) < 1e-3
        ok = np.isfinite(v) & (e < 5) & ~var
        return ra[ok], dec[ok], v[ok], e[ok]
    t = read_tsv(RAW / {"Draco": "w23_Draco_1.tsv", "UrsaMinor": "w23_Ursa_Minor_1.tsv"}[name])
    ra, dec = num(t["RAJ2000"]), num(t["DEJ2000"])
    v, e = num(t["VlosAvg"]), num(t["e_VlosAvg"])
    logg, plx, eplx = num(t["loggAvg"]), num(t["plx"]), num(t["e_plx"])
    bad = np.zeros(len(v), bool)
    for f in ("f_Chi2any", "f_Cany", "f_Vlosvar", "RRL", "AGN"):
        bad |= num(t[f]) == 1
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0) & (e < 5) & ~bad
    ok &= ~(logg > 4.0)  # карлики поля
    ok &= ~(np.abs(plx) > 3 * eplx + 0.1)
    return ra[ok], dec[ok], v[ok], e[ok]


def lnl(p, v, e, fg):
    f, v0, ls = p
    if not (0 < f < 1) or not (0 < ls < 3.5):
        return -np.inf
    s2 = np.exp(2 * ls) + e ** 2
    lm = -0.5 * (v - v0) ** 2 / s2 - 0.5 * np.log(2 * np.pi * s2)
    return np.sum(np.logaddexp(np.log(f) + lm, np.log(1 - f) + fg))


def field_fit(v, e, vsys):
    def nll(p):
        f, v0, ls, mf, lsf = p
        if not (0 < f < 1) or not (0 < ls < 3.5) or not (3 < lsf < 6):
            return np.inf
        s2, sf2 = np.exp(2 * ls) + e ** 2, np.exp(2 * lsf) + e ** 2
        lm = -0.5 * (v - v0) ** 2 / s2 - 0.5 * np.log(2 * np.pi * s2)
        lf = -0.5 * (v - mf) ** 2 / sf2 - 0.5 * np.log(2 * np.pi * sf2)
        return -np.sum(np.logaddexp(np.log(f) + lm, np.log(1 - f) + lf))
    r = minimize(nll, [0.8, vsys, np.log(9.0), vsys - 100, np.log(80.0)], method="Nelder-Mead",
                 options=dict(maxiter=10000))
    f, v0, ls, mf, lsf = r.x
    print(f"  field: mu={mf:.1f} s={np.exp(lsf):.1f} km/s, member fraction {f:.2f}")
    sf2 = np.exp(2 * lsf) + e ** 2
    return -0.5 * (v - mf) ** 2 / sf2 - 0.5 * np.log(2 * np.pi * sf2)


def fit(v, e, fg, seed=2):
    import emcee
    vs = np.median(v)
    r = minimize(lambda p: -lnl(p, v, e, fg), [0.9, vs, np.log(9.0)], method="Nelder-Mead")
    rng = np.random.default_rng(seed)
    st = r.x + 1e-3 * rng.standard_normal((16, 3))
    st[:, 0] = np.clip(st[:, 0], 0.01, 0.999)
    sam = emcee.EnsembleSampler(16, 3, lambda p: lnl(p, v, e, fg))
    sam.run_mcmc(st, 1500, progress=False)
    ch = sam.get_chain(discard=500, flat=True)
    s = np.exp(ch[:, 2])
    pc = lambda a: [float(np.percentile(a, 50)), float(np.percentile(a, 16)), float(np.percentile(a, 84))]
    return dict(n=int(len(v)), f=pc(ch[:, 0]), v0=pc(ch[:, 1]), s=pc(s))


def run(name):
    g = GAL[name]
    ra, dec, v, e = load(name)
    pm = json.loads((ROOT / "results" / "pm" / f"{name}.json").read_text())["pm0"]
    geo = geometry({"ra": ra, "dec": dec}, g)
    # перспектива: проекция общего 3D-движения на луч зрения каждой звезды минус на центр
    n0 = geo["n0"]
    V = VLOS[name] * n0 + K4 * g["D"] * (pm[0] * geo["e0"] + pm[1] * geo["N0"])
    v_corr = v - (geo["n"] @ V - VLOS[name])
    near = np.abs(v_corr - VLOS[name]) < 150
    v_corr, e, R = v_corr[near], e[near], geo["Rpc"][near]
    # поле Галактики: гауссиана, подогнанная вместе с членами по всем звёздам в окне +-150 км/с
    fg = field_fit(v_corr, e, VLOS[name])
    out = dict(galaxy=name, n=int(len(v_corr)))
    out["global"] = fit(v_corr, e, fg)
    memb = np.abs(v_corr - out["global"]["v0"][0]) < 3 * out["global"]["s"][0]
    k = NANN[name]
    edges = np.percentile(R[memb], np.linspace(0, 100, k + 1))
    edges[0], edges[-1] = 0, R.max() + 1
    out["annuli"] = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (R >= a) & (R < b)
        rr = fit(v_corr[m], e[m], fg[m])
        rr.update(R_lo=float(a), R_hi=float(b), R_med=float(np.median(R[m & memb])))
        out["annuli"].append(rr)
        print(f"  {name} R {a:6.0f}-{b:6.0f} (med {rr['R_med']:5.0f}) n={rr['n']:4d} f={rr['f'][0]:.2f} "
              f"s={rr['s'][0]:5.2f} +{rr['s'][2] - rr['s'][0]:.2f} -{rr['s'][0] - rr['s'][1]:.2f}", flush=True)
    gl = out["global"]
    print(f"{name}: n={out['n']} v0={gl['v0'][0]:.1f} s_los={gl['s'][0]:.2f} [{gl['s'][1]:.2f},{gl['s'][2]:.2f}]")
    od = ROOT / "results" / "los"
    od.mkdir(parents=True, exist_ok=True)
    (od / f"{name}.json").write_text(json.dumps(out))


if __name__ == "__main__":
    for n in sys.argv[1:] or list(GAL):
        run(n)
