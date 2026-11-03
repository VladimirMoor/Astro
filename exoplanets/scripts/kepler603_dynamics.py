"""N-body fit of the Kepler-603 b and c transit times with an unseen third planet.

    .venv/bin/python scripts/kepler603_dynamics.py grid [--workers 10]   # search over the unseen planet's period
    .venv/bin/python scripts/kepler603_dynamics.py nox                   # b and c alone, for comparison
    .venv/bin/python scripts/kepler603_solutions.py                      # pick, test and plot the solutions

Transit times are computed with TTVFast (Deck et al. 2014) for star + b + c + X,
all coplanar and edge-on (the TTVs hardly depend on X's inclination; X only has to
miss the transit, which needs ~2 deg, so its mass is m sin i). Kepler-603 d
(6.2 d, ~1.3 R_Earth) is left out: too light to matter. Free parameters per
planet: period, time of a reference conjunction, sqrt(e) cos w, sqrt(e) sin w, mass.

Data: b from this work (results/kepler603/K00564.01, flag ok) plus Holczer et
al. 2016 for epochs we did not time; c from this work.
Fits are made directly on the transit times (removing a straight line per planet instead
would hide a period shift, and near resonance the period sets the TTV shape). The grid step
"grid" fits from many starting periods and phases of X, checks each solution's stability
(MEGNO) and writes results/kepler603/dynamics_grid.jsonl.
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rebound
import ttvfast
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "kepler603"
M_STAR = 1.1                    # Msun
M_EARTH = 3.0035e-6             # Msun
M_JUP = 9.546e-4                # Msun
T_START, T_END = 100.0, 1800.0  # BKJD


def load_data():
    """{'b': (tc, err), 'c': (tc, err)} and the linear ephemerides used to number epochs."""
    data = {}
    for name, koi in (("b", "K00564.01"), ("c", "K00564.02")):
        t = pd.read_csv(OUT / koi / "transit_times.csv")
        t = t[(t.flag == "ok") & np.isfinite(t.tc_err)]
        tc, err = t.tc.values, t.tc_err.values
        if name == "b":
            h = pd.read_csv(OUT / "holczer_564.01.csv")
            far = np.min(np.abs(h.tc.values[:, None] - tc[None, :]), axis=1) > 5.0
            tc, err = np.concatenate([tc, h.tc.values[far]]), np.concatenate([err, h.err.values[far]])
        order = np.argsort(tc)
        data[name] = (tc[order], err[order])
    ephem = {}
    for name, (tc, err) in data.items():
        P0 = {"b": 21.064, "c": 127.907}[name]
        n = np.round((tc - tc[0]) / P0)
        P, T0 = np.polyfit(n, tc, 1)
        ephem[name] = (T0, P)
    return data, ephem


def mean_anomaly_at_start(P, T0, secosw, sesinw):
    """Mean anomaly [deg] at T_START for a planet that transits at T0 (TTVFast: transit at f = 90 deg - w)."""
    e = secosw**2 + sesinw**2
    w = np.arctan2(sesinw, secosw)
    f = np.pi / 2 - w
    E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2))
    M_tr = E - e * np.sin(E)
    return np.degrees(M_tr - 2 * np.pi * (T0 - T_START) / P) % 360, e, np.degrees(w)


def planets_from(p, inc_X=90.0, node_X=0.0):
    """p: 15 numbers, (P, T0, secosw, sesinw, mass [Mearth]) for b, c, X.
    inc_X, node_X [deg]: orientation of X's orbit (b and c are edge-on with node 0)."""
    out = []
    for k in range(3):
        P, T0, sc, ss, m = p[5 * k:5 * k + 5]
        M, e, w = mean_anomaly_at_start(P, T0, sc, ss)
        inc, node = (inc_X, node_X) if k == 2 else (90.0, 0.0)
        out.append(ttvfast.models.Planet(mass=m * M_EARTH, period=P, eccentricity=e, inclination=inc,
                                         longnode=node, argument=w, mean_anomaly=M))
    # TTVFast wants planets ordered by period (Jacobi coordinates)
    order = np.argsort([pl.period for pl in out])
    return [out[i] for i in order], order


def transit_times(p, inc_X=90.0, node_X=0.0):
    planets, order = planets_from(p, inc_X, node_X)
    dt = min(pl.period for pl in planets) / 30
    r = ttvfast.ttvfast(planets, M_STAR, T_START, dt, T_END)          # `total` is the end time, not the length
    idx, tt = np.array(r["positions"][0]), np.array(r["positions"][2])
    good = tt > T_START - 1
    return {"bcX"[order[i]]: np.sort(tt[good & (idx == i)]) for i in range(3)}


def residuals(p, data, ephem, profile=True, inc_X=90.0, node_X=0.0):
    """Normalised residuals. Each observed transit is matched to the nearest model transit
    (TTVs are far below P/2); with profile=True a straight line in epoch is fitted to the
    differences and removed per planet, which stands in for the planet's period and
    reference time (both enter the TTVs only weakly) and keeps the optimiser on the TTV shape."""
    try:
        model = transit_times(p, inc_X, node_X)
    except Exception:
        return np.full(sum(len(d[0]) for d in data.values()), 1e3)
    res = []
    for name, (tc, err) in data.items():
        mt = model[name]
        if len(mt) < 2:
            res.append(np.full(len(tc), 1e3))
            continue
        nearest = mt[np.clip(np.searchsorted(mt, tc), 1, len(mt) - 1) - np.array([0])]
        lower = mt[np.clip(np.searchsorted(mt, tc) - 1, 0, len(mt) - 1)]
        nearest = np.where(np.abs(tc - lower) < np.abs(tc - nearest), lower, nearest)
        d = tc - nearest
        if profile:
            T0, P = ephem[name]
            n = np.round((tc - T0) / P)
            A = np.column_stack([np.ones_like(n), n]) / err[:, None]
            coef = np.linalg.lstsq(A, d / err, rcond=None)[0]
            res.append(d / err - A @ coef)
        else:
            res.append(d / err)
    return np.concatenate(res)


def bounds(PX):
    """Masses of b and c within what their radii allow (b 4.3 R_Earth: 3-60 M_Earth; c ~10 R_Earth
    with the Gaia stellar radius: 10-300 M_Earth); e of b and c below ~0.3."""
    lo = [21.0, 145.0, -0.4, -0.4, 3.0, 127.5, 235.0, -0.4, -0.4, 10.0, PX * 0.97, T_START, -0.6, -0.6, 1.0]
    hi = [21.2, 195.0, 0.4, 0.4, 60.0, 128.3, 255.0, 0.4, 0.4, 300.0, PX * 1.03, T_START + PX * 1.03, 0.6, 0.6, 2.0e4]
    return lo, hi


def start(PX, phase, mX, ephem, eX=(0.0, 0.0)):
    (T0b, Pb), (T0c, Pc) = ephem["b"], ephem["c"]
    T0b += Pb * np.ceil((150.0 - T0b) / Pb)            # reference transits inside the bounds above
    T0c += Pc * np.ceil((240.0 - T0c) / Pc)
    return [Pb, T0b, 0.0, 0.0, 15.0, Pc, T0c, 0.0, 0.0, 60.0, PX, T_START + phase * PX, eX[0], eX[1], mX]


def fit_one(args):
    PX, phase, mX, eX = args
    data, ephem = load_data()
    lo, hi = bounds(PX)
    x0 = np.clip(start(PX, phase, mX, ephem, eX), np.array(lo) + 1e-9, np.array(hi) - 1e-9)
    try:
        r = least_squares(residuals, x0, args=(data, ephem, False), bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    except Exception as exc:
        return {"PX0": PX, "phase0": phase, "error": str(exc)[:100]}
    return {"PX0": PX, "phase0": phase, "mX0": mX, "chi2": float(np.sum(r.fun**2)), "n": len(r.fun), "p": r.x.tolist(),
            "megno": megno(r.x)}


def megno(p, orbits=1e5, inc_X=90.0, node_X=0.0):
    """MEGNO after `orbits` orbits of b (REBOUND, WHFast): ~2 for a regular system, grows if chaotic."""
    planets, _ = planets_from(p, inc_X, node_X)
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=M_STAR)
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = min(pl.period for pl in planets) / 25
    sim.init_megno()
    sim.exit_max_distance = 10.0
    try:
        sim.integrate(orbits * 21.06, exact_finish_time=0)
        return float(sim.megno())
    except rebound.Escape:
        return float("inf")


def grid(workers):
    regions = np.concatenate([np.geomspace(8.0, 18.0, 70), np.geomspace(24.5, 110.0, 160)])
    jobs = [(PX, ph, mX, (0.0, 0.0)) for PX in regions for ph in (0.0, 0.25, 0.5, 0.75) for mX in (100.0, 1000.0)]
    path = OUT / "dynamics_grid.jsonl"
    with ProcessPoolExecutor(workers) as pool, path.open("w") as fh:
        for i, res in enumerate(pool.map(fit_one, jobs, chunksize=4)):
            fh.write(json.dumps(res) + "\n")
            if i % 100 == 0:
                print(f"{i}/{len(jobs)}", flush=True)


def no_perturber():
    """b and c alone (X with ~zero mass far out): how bad is it?"""
    data, ephem = load_data()
    lo, hi = bounds(300.0)
    lo[14], hi[14] = 1e-4, 1e-3
    x0 = np.clip(start(300.0, 0.3, 5e-4, ephem), np.array(lo) + 1e-9, np.array(hi) - 1e-9)
    r = least_squares(residuals, x0, args=(data, ephem, False), bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    return float(np.sum(r.fun**2)), len(r.fun)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["grid", "nox"])
    parser.add_argument("--workers", type=int, default=10)
    args = parser.parse_args()
    if args.step == "grid":
        grid(args.workers)
    else:
        print("b + c only: chi2 = %.0f for %d points" % no_perturber())
