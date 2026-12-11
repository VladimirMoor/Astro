"""Does the neglected inner planet d (6.21 d, ~2 R_Earth) change the transit times of b and c?

Takes the highest-likelihood sample of the MCMC v2 chain (star + b + c + X), adds d on a circular, coplanar orbit
with masses of 2-15 M_Earth, and compares the TTVFast transit times of b and c with and without d (after removing
a straight line per planet, as in the fit). Also predicts the TTVs of d itself, to judge whether grouped timing of
d could test the model.
Usage: python scripts/kepler603_planet_d.py [refit | refit2]
  refit:  least squares with a straight line removed per planet (on top of the free periods); this extra freedom
          lets the fit drift to a family with e_b at its bound (0.32) and m_X ~ 0.63 M_J. Not the MCMC objective.
  refit2: the MCMC v2 objective (no line removed, density prior of b included), then MEGNO with d. Result
          (11 Dec 2026): d of 2-15 M_Earth changes chi2 by < 0.6 and leaves P_X, m_X and e_b in place, also
          when started from the e_b = 0.32 family.
"""
import json
import sys
from pathlib import Path

import numpy as np
import ttvfast

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn

P_D, T0_D = 6.2108, 132.443          # BKJD; pipeline ephemeris of KOI-564.03
OUT = dyn.OUT

data, ephem = dyn.load_data()


def best_sample():
    d = np.load(OUT / "mcmc_chain_v2.npz", allow_pickle=True)
    lp = d["log_prob"]
    k = np.unravel_index(np.argmax(lp), lp.shape)
    return d["chain"][k][:15].copy(), float(lp[k])


def times(p, m_d):
    planets, order = dyn.planets_from(p)
    names = ["bcX"[i] for i in order]
    if m_d > 0:
        M, e, w = dyn.mean_anomaly_at_start(P_D, T0_D, 0.0, 0.0)
        planets = [ttvfast.models.Planet(mass=m_d * dyn.M_EARTH, period=P_D, eccentricity=0.0, inclination=90.0,
                                         longnode=0.0, argument=w, mean_anomaly=M)] + planets
        names = ["d"] + names
    r = ttvfast.ttvfast(planets, dyn.M_STAR, dyn.T_START, P_D / 40, dyn.T_END)
    idx, tt = np.array(r["positions"][0]), np.array(r["positions"][2])
    good = tt > dyn.T_START - 1
    return {names[i]: np.sort(tt[good & (idx == i)]) for i in range(len(names))}


def detrend(t):
    n = np.arange(len(t))
    return t - np.polyval(np.polyfit(n, t, 1), n)


# ---- refit b, c, X with d included (python scripts/kepler603_planet_d.py refit) ----
def residuals_with_d(p, m_d, profile=True, prior=False):
    try:
        t = times(p, m_d)
    except Exception:
        return np.full(sum(len(v[0]) for v in data.values()), 1e3)
    res = []
    for name, (tc, err) in data.items():
        mt = t[name]
        if len(mt) < 2:
            return np.full(sum(len(v[0]) for v in data.values()), 1e3)
        j = np.clip(np.searchsorted(mt, tc), 1, len(mt) - 1)
        near = np.where(np.abs(tc - mt[j - 1]) < np.abs(tc - mt[j]), mt[j - 1], mt[j])
        dd = tc - near
        if not profile:
            res.append(dd / err)
            continue
        T0, P = ephem[name]
        nn = np.round((tc - T0) / P)
        A = np.column_stack([np.ones_like(nn), nn]) / err[:, None]
        coef = np.linalg.lstsq(A, dd / err, rcond=None)[0]
        res.append(dd / err - A @ coef)
    r = np.concatenate(res)
    if prior:
        r = np.append(r, density_prior_residual(p) * F_V2)
    return r


F_V2 = 1.64          # MCMC v2 error scale: the prior residual is scaled so that sum(r^2)/F^2 = chi2/F^2 + prior^2


def density_prior_residual(p):
    """(ratio - 1.2) / 0.25 as in the MCMC v2 (transit duration of b)."""
    eb = p[2] ** 2 + p[3] ** 2
    sin_w = p[3] / np.sqrt(eb) if eb > 0 else 0.0
    ratio = ((1 + eb * sin_w) / np.sqrt(1 - eb ** 2)) ** 3
    return (ratio - 1.2) / 0.25


def megno_with_d(p, m_d, orbits=1e5):
    import rebound
    planets, _ = dyn.planets_from(p)
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=dyn.M_STAR)
    if m_d > 0:
        M, e, w = dyn.mean_anomaly_at_start(P_D, T0_D, 0.0, 0.0)
        sim.add(m=m_d * dyn.M_EARTH, P=P_D, e=0.0, inc=np.pi / 2, omega=np.radians(w), M=np.radians(M))
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = (P_D if m_d > 0 else min(pl.period for pl in planets)) / 25
    sim.init_megno()
    sim.exit_max_distance = 10.0
    try:
        sim.integrate(orbits * 21.06, exact_finish_time=0)
        return float(sim.megno())
    except rebound.Escape:
        return float("inf")


def refit2(args):
    """Refit as in the MCMC (no line removed, density prior included, e_b up to ~0.7), then MEGNO with d."""
    from scipy.optimize import least_squares
    import kepler603_mcmc as mc
    m_d, x0, label = args
    lo, hi = mc.LO[:15].copy(), mc.HI[:15].copy()
    lo[[2, 3]], hi[[2, 3]] = -0.6, 0.6
    x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
    r = least_squares(residuals_with_d, x0, args=(m_d, False, True), bounds=(lo, hi), x_scale="jac",
                      diff_step=1e-6, max_nfev=4000)
    p = r.x
    tim = residuals_with_d(p, m_d, False, False)
    return {"m_d": m_d, "start": label, "chi2": float(np.sum(tim ** 2)), "prior_chi2": float(density_prior_residual(p) ** 2),
            "objective": float(np.sum(tim ** 2) / F_V2 ** 2 + density_prior_residual(p) ** 2),
            "P_X": float(p[10]), "m_X_jup_Mstar1.1": float(p[14] * dyn.M_EARTH / dyn.M_JUP),
            "e_b": float(p[2] ** 2 + p[3] ** 2), "w_b_deg": float(np.degrees(np.arctan2(p[3], p[2]))),
            "m_b": float(p[4]), "m_c": float(p[9]), "e_X": float(p[12] ** 2 + p[13] ** 2),
            "megno_with_d": megno_with_d(p, m_d), "p": p.tolist()}


def refit(args):
    from scipy.optimize import least_squares
    m_d, best = args
    import kepler603_mcmc as mc                       # same bounds as the MCMC (m_b >= 1 M_Earth etc.)
    lo, hi = mc.LO[:15], mc.HI[:15]
    x0 = np.clip(best, lo + 1e-9, hi - 1e-9)
    r = least_squares(residuals_with_d, x0, args=(m_d,), bounds=(lo, hi), x_scale="jac", diff_step=1e-6,
                      max_nfev=3000)
    p = r.x
    return {"m_d": m_d, "chi2_refit": float(np.sum(r.fun ** 2)), "nfev": int(r.nfev),
            "P_X": float(p[10]), "m_X_jup_Mstar1.1": float(p[14] * dyn.M_EARTH / dyn.M_JUP),
            "e_b": float(p[2] ** 2 + p[3] ** 2), "m_b": float(p[4]), "m_c": float(p[9])}


def main():
    best, lpbest = best_sample()
    base = times(best, 0)
    chi2_base = float(np.sum(dyn.residuals(best, data, ephem) ** 2))
    out = {"best_sample_lnprob": lpbest, "chi2_without_d": chi2_base, "rows": []}
    print(f"best sample: chi2 without d = {chi2_base:.1f}")
    for m_d in (2.0, 5.0, 10.0, 15.0):
        t = times(best, m_d)
        row = {"m_d": m_d}
        for pl in "bc":
            n = min(len(t[pl]), len(base[pl]))
            diff = detrend(t[pl][:n] - base[pl][:n]) * 1440
            row[f"max_shift_{pl}_min"] = float(np.max(np.abs(diff)))
            row[f"rms_shift_{pl}_min"] = float(np.std(diff))
        td = detrend(t["d"]) * 1440
        row["ttv_d_semiamp_min"] = float((np.max(td) - np.min(td)) / 2)
        row["ttv_d_rms_min"] = float(np.std(td))
        # chi2 of the same b, c, X solution with d added (no refit)
        res = []
        for name, (tc, err) in data.items():
            mt = t[name]
            j = np.clip(np.searchsorted(mt, tc), 1, len(mt) - 1)
            near = np.where(np.abs(tc - mt[j - 1]) < np.abs(tc - mt[j]), mt[j - 1], mt[j])
            dd = tc - near
            T0, P = ephem[name]
            nn = np.round((tc - T0) / P)
            A = np.column_stack([np.ones_like(nn), nn]) / err[:, None]
            coef = np.linalg.lstsq(A, dd / err, rcond=None)[0]
            res.append(dd / err - A @ coef)
        row["chi2_with_d"] = float(np.sum(np.concatenate(res) ** 2))
        out["rows"].append(row)
        print(json.dumps(row))

    med_err = {pl: float(np.median(data[pl][1]) * 1440) for pl in "bc"}
    out["median_timing_error_min"] = med_err
    print("median timing errors (min):", med_err)
    (OUT / "planet_d_test.json").write_text(json.dumps(out, indent=1))
    print("wrote planet_d_test.json")

    if len(sys.argv) > 1 and sys.argv[1] == "refit":
        from multiprocessing import Pool
        with Pool(5) as pool:
            rows = pool.map(refit, [(m, best) for m in (0.0, 2.0, 5.0, 10.0, 15.0)])
        for r in rows:
            print(json.dumps(r))
        out["refit"] = rows
        (OUT / "planet_d_test.json").write_text(json.dumps(out, indent=1))
        print("wrote planet_d_test.json (with refits)")

    if len(sys.argv) > 1 and sys.argv[1] == "refit2":
        from multiprocessing import Pool
        old = json.loads((OUT / "planet_d_test.json").read_text())
        starts = [("mcmc_best", best)]
        if "refit2" in old:
            pass
        tasks = []
        for m in (0.0, 2.0, 5.0, 10.0, 15.0):
            tasks.append((m, best, "mcmc_best"))
        with Pool(8) as pool:
            first = pool.map(refit2, tasks)
        # second round: start every m_d from the best solution found at the heaviest d (the other family)
        alt = min((r for r in first if r["m_d"] >= 5), key=lambda r: r["objective"])
        with Pool(8) as pool:
            second = pool.map(refit2, [(m, np.array(alt["p"]), f"alt_from_m_d={alt['m_d']}") for m in (0.0, 2.0, 5.0, 10.0, 15.0)])
        rows = first + second
        for r in rows:
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != "p"}))
        out["refit2"] = rows
        (OUT / "planet_d_test.json").write_text(json.dumps(out, indent=1))
        print("wrote planet_d_test.json (refit2)")


if __name__ == "__main__":
    main()
