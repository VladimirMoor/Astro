"""Kepler-603: long integrations of the N-body solutions (chaotic is not the same as unstable).

    .venv/bin/python scripts/kepler603_longterm.py [--orbits 1e7 --workers 6] [--mb 15 25 --out longterm_1e8.csv]

MEGNO only says whether the orbits are regular. Here each solution (the best
coplanar one refitted with the mass of b fixed at 3, 8, 15, 25 M_Earth, and an
inclined variant) is integrated with REBOUND/WHFast for --orbits orbits of b,
recording the ranges of the semi-major axes and eccentricities and stopping at an
escape or a close encounter (closer than 3 mutual Hill radii of b and X).
Writes results/kepler603/longterm.csv.
"""

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rebound
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn

YEAR = 365.25


def fit_fixed_mb(m_b, inc_X=90.0):
    data, ephem = dyn.load_data()
    s = pd.read_csv(dyn.OUT / "dynamics_solutions.csv")
    row = s[s.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
    p = np.array(json.loads(row.p))
    lo, hi = map(np.array, dyn.bounds(row.PX))
    lo[[0, 5]] -= 0.2; hi[[0, 5]] += 0.2
    lo[[1, 6]] -= 5.0; hi[[1, 6]] += 5.0
    lo[4], hi[4] = m_b - 1e-6, m_b + 1e-6
    p[4] = m_b
    r = least_squares(dyn.residuals, np.clip(p, lo + 1e-9, hi - 1e-9), args=(data, ephem, False, inc_X, 0.0),
                      bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    return r.x, float(np.sum(r.fun**2))


def integrate(job):
    m_b, inc_X, orbits = job
    p, chi2 = fit_fixed_mb(m_b, inc_X)
    planets, order = dyn.planets_from(p, inc_X, 0.0)
    names = ["bcX"[i] for i in order]
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=dyn.M_STAR)
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = planets[0].period / 30
    ib, iX = names.index("b") + 1, names.index("X") + 1
    hill = ((sim.particles[ib].m + sim.particles[iX].m) / (3 * dyn.M_STAR)) ** (1 / 3) * \
        0.5 * (sim.particles[ib].a + sim.particles[iX].a)
    sim.exit_min_distance = 3 * hill
    sim.exit_max_distance = 10.0
    t_end = orbits * planets[0].period
    stats = {n: {"a": [np.inf, 0.0], "e": [np.inf, 0.0]} for n in names}
    status, t_stop, start = "survived", t_end, time.time()
    for t in np.linspace(0, t_end, 2001)[1:]:
        try:
            sim.integrate(t, exact_finish_time=0)
        except (rebound.Escape, rebound.Encounter) as exc:
            status, t_stop = type(exc).__name__.lower(), sim.t
            break
        for k, n in enumerate(names, start=1):
            o = sim.particles[k].orbit(primary=sim.particles[0])
            stats[n]["a"] = [min(stats[n]["a"][0], o.a), max(stats[n]["a"][1], o.a)]
            stats[n]["e"] = [min(stats[n]["e"][0], o.e), max(stats[n]["e"][1], o.e)]
    out = {"m_b": m_b, "inc_X": inc_X, "chi2": chi2, "status": status, "t_years": t_stop / YEAR,
           "cpu_s": round(time.time() - start)}
    for n in names:
        out[f"e_{n}_max"] = stats[n]["e"][1]
        out[f"a_{n}_spread"] = (stats[n]["a"][1] - stats[n]["a"][0]) / stats[n]["a"][0]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--orbits", type=float, default=1e7)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--mb", type=float, nargs="*", default=None, help="only these masses of b, coplanar")
    parser.add_argument("--out", default="longterm.csv")
    args = parser.parse_args()
    if args.mb:
        jobs = [(m_b, 90.0, args.orbits) for m_b in args.mb]
    else:
        jobs = [(m_b, 90.0, args.orbits) for m_b in (3.0, 8.0, 15.0, 25.0)] + [(15.0, 80.0, args.orbits)]
    with ProcessPoolExecutor(args.workers) as pool:
        res = pd.DataFrame(list(pool.map(integrate, jobs)))
    res.to_csv(dyn.OUT / args.out, index=False)
    print(res.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
