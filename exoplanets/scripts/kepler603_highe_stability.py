"""Stability of the high-e_b solution families of Kepler-603 found by nested sampling (kepler603_nested.py).

    .venv/bin/python scripts/kepler603_highe_stability.py [--per-family 8 --years 1e5 --workers 4]

Families: nested_samples_v3.csv (full P_X range; e_b ~ 0.6, w_b ~ -15 deg, P_X ~ 64.0 d) and
nested_samples_v3hi.csv (P_X > 63.4 d; e_b ~ 0.7, w_b ~ -154 deg). With e_b this high WHFast at
P_b/25 is not trustworthy near pericentre, so this uses IAS15 (adaptive). A run stops as unstable when a
planet leaves 10 AU, reaches e > 0.95, or its semi-major axis changes by more than 20%.
Writes results/kepler603/highe_stability.csv (--out).
"""

import argparse
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import rebound

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn  # noqa: E402

COLS = ["P_b", "T0_b", "secw_b", "sesw_b", "m_b", "P_c", "T0_c", "secw_c", "sesw_c", "m_c",
        "P_X", "T0_X", "secw_X", "sesw_X", "m_X"]
FAMILIES = {"v3 (w_b ~ -15)": "nested_samples_v3.csv", "v3hi (w_b ~ -154)": "nested_samples_v3hi.csv",
            "v3lo (e_b ~ 0.42, P_X 62.9)": "nested_samples_v3lo.csv"}


def integrate(args):
    family, idx, p, years = args
    planets, _ = dyn.planets_from(p, 90.0, 0.0)
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=dyn.M_STAR)
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "ias15"
    sim.exit_max_distance = 10.0
    sim.init_megno()
    ps = sim.particles
    a0 = np.array([ps[k].orbit(primary=ps[0]).a for k in range(1, sim.N)])
    e_max = np.array([ps[k].orbit(primary=ps[0]).e for k in range(1, sim.N)])
    t0, status, t_end = time.time(), "survived", years
    try:
        for t in np.geomspace(10.0, years, 400):
            sim.integrate(t * 365.25, exact_finish_time=0)
            orb = [ps[k].orbit(primary=ps[0]) for k in range(1, sim.N)]
            e = np.array([o.e for o in orb])
            a = np.array([o.a for o in orb])
            e_max = np.maximum(e_max, e)
            if np.any(e > 0.95) or np.any(np.abs(a / a0 - 1) > 0.2):
                status, t_end = "unstable", t
                break
    except rebound.Escape:
        status, t_end = "escape", sim.t / 365.25
    megno = float(sim.megno()) if status == "survived" else np.nan
    row = {"family": family, "sample": idx, "e_b0": p[2] ** 2 + p[3] ** 2, "m_X": p[14], "m_b": p[4], "m_c": p[9],
           "P_X": p[10], "status": status, "t_years": t_end, "megno": megno,
           "e_max_b": e_max[0], "e_max_c": e_max[1], "e_max_X": e_max[2], "cpu_s": time.time() - t0}
    print(row, flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--per-family", type=int, default=8)
    parser.add_argument("--years", type=float, default=1e5)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--families", nargs="+", default=list(FAMILIES), help="keys of FAMILIES")
    parser.add_argument("--out", default="highe_stability.csv")
    args = parser.parse_args()
    rng = np.random.default_rng(7)
    jobs = []
    for family in args.families:
        fname = FAMILIES[family]
        df = pd.read_csv(dyn.OUT / fname)
        for i in rng.choice(len(df), args.per_family, replace=False):
            jobs.append((family, int(i), df.iloc[i][COLS].values.astype(float), args.years))
    with Pool(args.workers) as pool:
        rows = pool.map(integrate, jobs, chunksize=1)
    out = pd.DataFrame(rows)
    out.to_csv(dyn.OUT / args.out, index=False)
    print(out.groupby(["family", "status"]).size())


if __name__ == "__main__":
    main()
