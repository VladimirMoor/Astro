"""KOI-190 (KIC 5771719): joint light-travel-time + dynamical model of the eclipse times of a hierarchical triple.

    .venv/bin/python scripts/koi190_triple.py fit [--mA 1.0 --starts 24]          # coplanar mass scan + free fits
    .venv/bin/python scripts/koi190_triple.py fit --constrain-incl                 # eclipse depth kept constant
    .venv/bin/python scripts/koi190_triple.py profile --constrain-incl             # chi2 at fixed m_C
    .venv/bin/python scripts/koi190_triple.py plot

Why: the Keplerian light-travel-time (LTTE) fit gives P3 = 270 d, a12 sin i = 0.58 au and a mass function of
0.36 Msun, i.e. a third star of >~1.3 Msun. With P3/P1 = 22 such a star would also perturb the 12.26-d orbit
directly, by tens of minutes (Borkovits et al. 2016), yet the observed variation is ~5 min. The full model decides
how much of the signal is light time and how much dynamics, and which masses and mutual inclinations are allowed.

System (Santerne et al. 2012, SOPHIE): star A (assumed --mA) eclipsed every 12.26 d by a low-mass star B
(K_A = 14.19 km/s -> m_B from the mass function); a third, fainter star C in the spectrum drifts by ~42 m/s/d.
Model: REBOUND (WHFast, Jacobi coordinates), A + B on a circular edge-on inner orbit, C on an outer orbit with free
mass, period, e, omega, mean anomaly, inclination and node (mutual inclination from the last two). The observer is
along +z; an eclipse is the time B passes in front of A (minimum sky separation, z_B > z_A), and its observed time
is delayed by -z_A / c. A straight line in epoch is removed from the residuals (absorbs P1 and T0).
Data: the 81 Kepler eclipse times and 3 TESS sector offsets used by scripts/ltte_fit.py.
With --constrain-incl the change of the inner orbit's sky inclination over the Kepler span is added as one more
data point (0 +- 0.047 deg, from the constant eclipse depth), which rules out solutions that tilt the eclipsing pair.
Writes results/fp_ss_shallow/K00190.01/triple_fit_mA<mA>[_incl].json, triple_profile_mA<mA>.json and
triple_fit_mA<mA>.png.
"""

import argparse
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import rebound
from scipy.optimize import brentq, least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ltte_fit import load

D = Path(__file__).resolve().parent.parent / "results" / "fp_ss_shallow" / "K00190.01"
C_AU_DAY = 173.1446
K_A = 14.186                                    # km/s, Santerne et al. 2012
S, DATA = load(D, "tess_sectors.csv")
T0, P1 = S["t0_bkjd"], S["period"]
TESS_RANGES = {}
_ts = pd.read_csv(D / "tess_sectors.csv")
for _, r in _ts.iterrows():
    TESS_RANGES[r.epoch] = (int(r.epoch_first), int(r.epoch_last))
EP = DATA.epoch.values.astype(float)
OC = (DATA.tc.values - T0 - P1 * EP)
ERR = DATA.err.values
N_MAX = int(np.ceil(EP.max())) + 1
NAMES = ["m_C", "P3", "secw", "sesw", "M3_deg", "inc3_deg", "node3_deg"]


def m_b(mA):
    """Mass of B from the SB1 mass function of A (circular orbit, edge-on)."""
    f = P1 * 86400 * (K_A * 1e3) ** 3 / (2 * np.pi * 6.674e-11) / 1.989e30
    return brentq(lambda m: m**3 / (mA + m) ** 2 - f, 1e-4, 2.0)


def build(p, mA):
    mC, P3, secw, sesw, M3, inc3, node3 = p
    e3 = secw**2 + sesw**2
    w3 = np.arctan2(sesw, secw)
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.t = T0
    sim.add(m=mA)
    sim.add(m=m_b(mA), P=P1, e=0.0, inc=np.pi / 2, Omega=0.0, omega=np.pi / 2, f=0.0)     # B in front of A at T0
    sim.add(m=mC, P=P3, e=e3, inc=np.radians(inc3), Omega=np.radians(node3), omega=w3, M=np.radians(M3))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = P1 / 80
    return sim


def g(sim):
    a, b = sim.particles[0], sim.particles[1]
    dx, dy, dvx, dvy = b.x - a.x, b.y - a.y, b.vx - a.vx, b.vy - a.vy
    return dx * dvx + dy * dvy


def eclipse_times(p, mA, n_max=N_MAX):
    """Observed (light-time delayed) primary eclipse times for epochs 0..n_max-1."""
    sim = build(p, mA)
    out = np.full(n_max, np.nan)
    t_prev, period = T0, P1
    for n in range(n_max):
        guess = T0 if n == 0 else t_prev + period
        lo, hi = guess - 0.2, guess + 0.2
        sim.integrate(lo, exact_finish_time=1)
        snap = sim.copy()

        def gt(t):
            s = snap.copy()
            s.integrate(t, exact_finish_time=1)
            return g(s)
        try:
            t = brentq(gt, lo, hi, xtol=1e-7)
        except ValueError:
            return out
        s = snap.copy()
        s.integrate(t, exact_finish_time=1)
        if s.particles[1].z < s.particles[0].z:                     # secondary conjunction: should not happen
            return out
        out[n] = t - s.particles[0].z / C_AU_DAY
        if n > 0:
            period = t - t_prev
        t_prev = t
    return out


def model_oc(p, mA):
    tt = eclipse_times(p, mA)
    oc = tt - T0 - P1 * np.arange(len(tt))
    m = np.empty(len(EP))
    for i, e in enumerate(EP):
        if e in TESS_RANGES:
            a, b = TESS_RANGES[e]
            m[i] = np.nanmean(oc[a:b + 1])
        else:
            m[i] = oc[int(e)]
    return m


# Eclipse depth is constant over Kepler: -1.0 +- 0.8 % per 1000 d (81 eclipses). With b = 0.82, k = 0.109,
# a/R = 14.9 from the transit template, d(depth)/depth = -1.3 per unit of b, so |db| over the 1411-d Kepler span
# is <~ 0.012 (1 sigma), i.e. the sky inclination of the inner orbit changed by less than 0.047 deg.
INCL_SPAN, INCL_SIGMA_DEG = 1411.0, 0.047
import os as _os
CONSTRAIN_INCL = _os.environ.get("KOI190_CONSTRAIN_INCL") == "1"


def incl_drift(p, mA, span=INCL_SPAN):
    """Change of the inner orbit's sky inclination over `span` days, degrees."""
    sim = build(p, mA)
    i0 = sim.particles[1].orbit(primary=sim.particles[0]).inc
    sim.integrate(T0 + span)
    return float(np.degrees(sim.particles[1].orbit(primary=sim.particles[0]).inc - i0))


def residuals(p, mA):
    n_out = len(EP) + (1 if CONSTRAIN_INCL else 0)
    if p[0] <= 0 or not (0 <= p[2] ** 2 + p[3] ** 2 < 0.9):
        return np.full(n_out, 1e3)
    m = model_oc(p, mA)
    if not np.all(np.isfinite(m)):
        return np.full(n_out, 1e3)
    d = OC - m
    A = np.column_stack([np.ones_like(EP), EP]) / ERR[:, None]
    coef = np.linalg.lstsq(A, d / ERR, rcond=None)[0]
    r = d / ERR - A @ coef
    if CONSTRAIN_INCL:
        r = np.append(r, incl_drift(p, mA) / INCL_SIGMA_DEG)
    return r


def mutual_inclination(inc3, node3):
    """Angle between the inner orbit (inc 90, node 0) and the outer one, degrees."""
    i1, i2, dO = np.pi / 2, np.radians(inc3), np.radians(node3)
    return np.degrees(np.arccos(np.cos(i1) * np.cos(i2) + np.sin(i1) * np.sin(i2) * np.cos(dO)))


def fit_one(args):
    p0, mA, lo, hi = args
    try:
        r = least_squares(residuals, p0, args=(mA,), bounds=(lo, hi), x_scale="jac", diff_step=1e-4, max_nfev=400)
        return {"p0": list(p0), "p": list(r.x), "chi2": float(np.sum(r.fun**2))}
    except Exception as ex:                                        # noqa: BLE001
        return {"p0": list(p0), "error": str(ex)}


def fit(mA, n_starts, workers, coplanar_only=False):
    rng = np.random.default_rng(5)
    lo = np.array([0.001, 240.0, -0.95, -0.95, -720.0, 0.0, -180.0])
    hi = np.array([4.0, 300.0, 0.95, 0.95, 720.0, 180.0, 180.0])
    starts = []
    for k in range(n_starts):
        e = 0.49
        w = rng.uniform(0, 2 * np.pi)
        mC = [0.01, 0.03, 0.1, 1.3][k % 4]
        inc3, node3 = (90.0, 0.0) if (coplanar_only or k % 3 == 0) else (rng.uniform(20, 160), rng.uniform(-180, 180))
        if CONSTRAIN_INCL and k % 3 == 1:
            node3 = rng.choice([0.0, 180.0]) + rng.uniform(-5, 5)
        starts.append((np.array([mC, 270.0, np.sqrt(e) * np.cos(w), np.sqrt(e) * np.sin(w),
                                 rng.uniform(0, 360), inc3, node3]), mA, lo, hi))
    with Pool(workers) as pool:
        res = pool.map(fit_one, starts)
    res = [r for r in res if "chi2" in r]
    for r in res:
        p = r["p"]
        r.update({"e3": p[2] ** 2 + p[3] ** 2, "w3_deg": float(np.degrees(np.arctan2(p[3], p[2]))),
                  "mutual_inc_deg": float(mutual_inclination(p[5], p[6]))})
    res.sort(key=lambda r: r["chi2"])
    return res


def coplanar_scan(mA, workers):
    """Best chi2 as a function of m_C with the outer orbit coplanar (inc 90, node 0) and edge-on."""
    out = []
    lo = np.array([0, 240.0, -0.95, -0.95, -720.0, 89.999, -0.001])
    hi = np.array([0, 300.0, 0.95, 0.95, 720.0, 90.001, 0.001])
    jobs = []
    rng = np.random.default_rng(9)
    for mC in [0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5, 1.3]:
        for k in range(4):
            w = rng.uniform(0, 2 * np.pi)
            l2, h2 = lo.copy(), hi.copy()
            l2[0], h2[0] = mC * 0.999, mC * 1.001
            jobs.append((np.array([mC, 270.0, 0.7 * np.cos(w), 0.7 * np.sin(w), rng.uniform(0, 360), 90.0, 0.0]),
                         mA, l2, h2))
    with Pool(workers) as pool:
        res = pool.map(fit_one, jobs)
    for mC in sorted({j[0][0] for j in jobs}):
        best = min((r for r in res if "chi2" in r and abs(r["p"][0] - mC) < 1e-3 * mC + 1e-9),
                   key=lambda r: r["chi2"], default=None)
        if best:
            out.append({"m_C": mC, "chi2": best["chi2"], "p": best["p"]})
    return out


def profile(mA, workers, masses=(0.03, 0.05, 0.07, 0.085, 0.1, 0.12, 0.15, 0.2, 0.3)):
    """Best chi2 at fixed m_C (eclipse-depth constraint on), started from the best solutions of each family."""
    res = json.loads((D / f"triple_fit_mA{mA:g}_incl.json").read_text())["free"]
    seeds, seen = [], []
    for r in res:                                                   # best solution of each distinct family
        key = round(r["mutual_inc_deg"] / 10)
        if r["chi2"] < 300 and key not in seen:
            seen.append(key)
            seeds.append(np.array(r["p"]))
    lo = np.array([0.0, 240.0, -0.95, -0.95, -720.0, 0.0, -180.0])
    hi = np.array([0.0, 300.0, 0.95, 0.95, 720.0, 180.0, 180.0])
    jobs = []
    for mC in masses:
        for p0 in seeds:
            l2, h2, q = lo.copy(), hi.copy(), p0.copy()
            l2[0], h2[0], q[0] = mC * 0.999, mC * 1.001, mC
            jobs.append((q, mA, l2, h2))
    with Pool(workers) as pool:
        out = pool.map(fit_one, jobs)
    for r in out:
        if "chi2" in r:
            r["mutual_inc_deg"] = float(mutual_inclination(r["p"][5], r["p"][6]))
            r["incl_drift_deg"] = incl_drift(np.array(r["p"]), mA)
            r["incl_drift_tess_deg"] = incl_drift(np.array(r["p"]), mA, span=5350.0)
    return out


def plot(mA):
    """O-C with the LTTE-only fit and the best triple solutions (Kepler and TESS panels); chi2 against m_C."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ltte_fit import ltte
    res = json.loads((D / f"triple_fit_mA{mA:g}.json").read_text())
    prof = [r for r in json.loads((D / f"triple_profile_mA{mA:g}.json").read_text()) if "chi2" in r]
    fam = {"retro": [r for r in prof if r["mutual_inc_deg"] > 90], "pro": [r for r in prof if 15 < r["mutual_inc_deg"] < 90]}
    for f in fam:                                                   # best chi2 per mass within the family
        best = {}
        for r in fam[f]:
            if r["p"][0] not in best or r["chi2"] < best[r["p"][0]]["chi2"]:
                best[r["p"][0]] = r
        fam[f] = [best[m] for m in sorted(best)]
    lt = json.loads((D / "ltte_fit.json").read_text())
    blue, orange, ink, muted, grid = "#257de0", "#f47230", "#1f1f1f", "#9c9c9c", "#e6e6e6"
    t_ep = T0 + P1 * EP
    kep = DATA.source.values == "Kepler"
    ep_f = np.arange(N_MAX + 4, dtype=float)
    t_f = T0 + P1 * ep_f
    lin = np.column_stack([np.ones_like(EP), EP]) / ERR[:, None]

    def line(m_data):
        return np.linalg.lstsq(lin, (OC - m_data) / ERR, rcond=None)[0]

    m_lt_d = ltte(t_ep, lt["P3_days"], lt["A_min"] / 1440, lt["e"], lt["omega_rad"], lt["tau_bkjd"])
    m_lt_f = ltte(t_f, lt["P3_days"], lt["A_min"] / 1440, lt["e"], lt["omega_rad"], lt["tau_bkjd"])
    c0 = line(m_lt_d)
    ref_f, ref_d = c0[0] + c0[1] * ep_f, c0[0] + c0[1] * EP
    curves = [(f"light time only (Keplerian), chi2 {lt['chi2']:.0f}", m_lt_d, m_lt_f, muted, "--")]
    best_cop = min(res["coplanar_scan"], key=lambda r: r["chi2"])
    picks = [(f"triple, coplanar, m_C = {best_cop['p'][0]:.2f}", best_cop, blue)]
    bi = min(fam["retro"], key=lambda r: r["chi2"])
    picks.append((f"triple, retrograde (mutual inclination {bi['mutual_inc_deg']:.0f} deg), m_C = {bi['p'][0]:.3f}",
                  bi, orange))
    for lab, r, col in picks:
        p = np.array(r["p"])
        md = model_oc(p, mA)
        chi2 = float(np.sum(((OC - md) / ERR - lin @ line(md)) ** 2))
        curves.append((f"{lab}, chi2 {chi2:.0f}", md, eclipse_times(p, mA, n_max=len(ep_f)) - T0 - P1 * ep_f, col, "-"))

    fig = plt.figure(figsize=(8.5, 7.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[4, 1], height_ratios=[1.4, 1], wspace=0.06, hspace=0.55)
    axk, axt = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[1, :])
    for ax in (axk, axt):
        for lab, md, mf, col, ls in curves:
            c = line(md)
            ax.plot(t_f, (mf + c[0] + c[1] * ep_f - ref_f) * 1440, color=col, ls=ls, lw=1.5, label=lab)
        ax.errorbar(t_ep[kep], (OC - ref_d)[kep] * 1440, ERR[kep] * 1440, fmt="o", ms=3.5, color=ink,
                    ecolor=muted, lw=0.8, label="Kepler eclipses", zorder=5)
        ax.errorbar(t_ep[~kep], (OC - ref_d)[~kep] * 1440, ERR[~kep] * 1440, fmt="s", ms=6, mfc="white",
                    color=ink, ecolor=muted, lw=0.8, label="TESS sectors (mean of 3-4 eclipses)", zorder=5)
        ax.grid(color=grid, lw=0.6)
        ax.set_ylim(-32, 14)
    axk.set_xlim(80, 1620)
    axt.set_xlim(5440, 5700)
    axt.tick_params(labelleft=False)
    axk.set_ylabel("O - C (minutes)")
    axk.set_xlabel("time, Kepler (BKJD = BJD - 2454833)")
    axt.set_xlabel("TESS 2024")
    axk.set_title("KOI-190: eclipse timing variations and three models", loc="left")
    axk.legend(fontsize=8, loc="upper left", bbox_to_anchor=(0.0, -0.16), ncol=2, frameon=False)
    sc = res["coplanar_scan"]
    ax2.plot([r["m_C"] for r in sc], [r["chi2"] for r in sc], "o-", color=blue, ms=6, lw=1.6,
             label="coplanar outer orbit")
    ax2.plot([r["p"][0] for r in fam["retro"]], [r["chi2"] for r in fam["retro"]], "D-", color=orange, ms=5, lw=1.6,
             label="retrograde, mutual inclination 148-166 deg")
    ax2.plot([r["p"][0] for r in fam["pro"]], [r["chi2"] for r in fam["pro"]], "D:", color=muted, ms=5, mfc="white",
             lw=1.4, label="prograde, 25-38 deg: excluded (TESS eclipses would be 1.4x longer or gone)")
    mc_path = D / "mcmc_summary.json"
    if mc_path.exists():
        q = json.loads(mc_path.read_text())["tess_ok"]["m_C"]
        ax2.axvspan(q["median"] - q["minus"], q["median"] + q["plus"], color=orange, alpha=0.15, lw=0,
                    label=f"MCMC 68% (m_A free, 1.2 +- 0.2): m_C = {q['median']:.3f} "
                          f"-{q['minus']:.3f} +{q['plus']:.3f}")
    ax2.axhline(lt["chi2"], color=muted, ls="--", lw=1.2, label="light time only")
    ax2.set_xscale("log")
    ax2.set_ylim(150, 1100)
    ax2.set_xlabel("mass of the third body m_C (solar masses; star A assumed 1.0). Inclined fits keep the eclipse depth constant")
    ax2.set_ylabel("chi2 (84 points)")
    ax2.grid(color=grid, lw=0.6)
    ax2.legend(fontsize=8, frameon=False, loc="upper left")
    out = D / f"triple_fit_mA{mA:g}.png"
    fig.savefig(out, dpi=140, bbox_inches="tight")
    (D / "note").mkdir(exist_ok=True)
    fig.savefig(D / "note" / "fig1.pdf", bbox_inches="tight")
    fig.savefig(D / "note" / "fig1.png", dpi=200, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["fit", "profile", "plot", "time"])
    ap.add_argument("--mA", type=float, default=1.0)
    ap.add_argument("--starts", type=int, default=24)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--constrain-incl", action="store_true",
                    help="add the constant eclipse depth (inner sky inclination fixed to 0.047 deg) as a data point")
    a = ap.parse_args()
    if a.constrain_incl:
        import os
        os.environ["KOI190_CONSTRAIN_INCL"] = "1"
        CONSTRAIN_INCL = True
    sfx = "_incl" if a.constrain_incl else ""
    if a.step == "time":
        import time
        p = np.array([1.3, 270.0, 0.1, 0.69, 100.0, 90.0, 0.0])
        t = time.time(); r = residuals(p, a.mA); print(f"{time.time() - t:.2f} s per model; chi2 {np.sum(r**2):.0f}; "
                                                       f"m_B = {m_b(a.mA):.3f}; n = {len(EP)}")
    elif a.step == "profile":
        prof = profile(a.mA, a.workers)
        (D / f"triple_profile_mA{a.mA:g}.json").write_text(json.dumps(prof, indent=2, default=float))
        for r in sorted((r for r in prof if "chi2" in r), key=lambda r: (r["p"][0], r["chi2"])):
            print(f"m_C {r['p'][0]:.3f}  chi2 {r['chi2']:.1f}  i_mut {r['mutual_inc_deg']:.0f}  e {r['p'][2]**2 + r['p'][3]**2:.2f}"
                  f"  drift Kepler {r['incl_drift_deg']:.3f}  by TESS {r['incl_drift_tess_deg']:.2f} deg", flush=True)
    elif a.step == "plot":
        plot(a.mA)
    elif a.step == "fit":
        out = {"mA": a.mA, "mB": m_b(a.mA), "n": int(len(EP)), "names": NAMES}
        if a.constrain_incl:                                       # coplanar orbits do not tilt: same scan
            out["coplanar_scan"] = json.loads((D / f"triple_fit_mA{a.mA:g}.json").read_text())["coplanar_scan"]
        else:
            out["coplanar_scan"] = coplanar_scan(a.mA, a.workers)
        print(json.dumps(out["coplanar_scan"], indent=1, default=float), flush=True)
        out["free"] = fit(a.mA, a.starts, a.workers)
        for r in out["free"]:
            r["incl_drift_deg"] = incl_drift(np.array(r["p"]), a.mA)
        (D / f"triple_fit_mA{a.mA:g}{sfx}.json").write_text(json.dumps(out, indent=2, default=float))
        for r in out["free"][:8]:
            print(f"chi2 {r['chi2']:.1f}  m_C {r['p'][0]:.2f}  P3 {r['p'][1]:.1f}  e {r['e3']:.2f}  "
                  f"i_mut {r['mutual_inc_deg']:.0f}  inc3 {r['p'][5]:.0f}  node3 {r['p'][6]:.0f}  "
                  f"drift {r['incl_drift_deg']:.3f} deg")
