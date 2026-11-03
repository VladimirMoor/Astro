"""Kepler-603: can a mutually inclined unseen planet keep the system stable with a realistic mass of b?

    .venv/bin/python scripts/kepler603_inclination.py [--workers 10]

The coplanar best solution (X at ~62.85 d) is regular only for m_b <~ 8 M_Earth,
light for a 4.3 R_Earth planet. Here the mass of b is fixed (8, 15, 25 M_Earth),
X's orbit is tilted (inclination i_X to the sky, node offset dOmega from b and c,
which are edge-on), the other 15 parameters are refitted, and the solution is
integrated with REBOUND (MEGNO over 1e5 orbits of b). The mutual inclination
follows from cos(phi) = sin(i_X) cos(dOmega). X does not transit if
|90 - i_X| > ~1.3 deg (a/R* ~ 44); with i_X = 90 and dOmega != 0 it would transit.
Writes results/kepler603/inclination.csv.
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn


def run(job):
    m_b, inc_X, node_X = job
    data, ephem = dyn.load_data()
    s = pd.read_csv(dyn.OUT / "dynamics_solutions.csv")
    row = s[s.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
    p = np.array(json.loads(row.p))
    lo, hi = map(np.array, dyn.bounds(row.PX))
    lo[[0, 5]] -= 0.2; hi[[0, 5]] += 0.2
    lo[[1, 6]] -= 5.0; hi[[1, 6]] += 5.0
    lo[4], hi[4] = m_b - 1e-6, m_b + 1e-6
    p[4] = m_b
    p[14] /= max(np.sin(np.radians(inc_X)), 0.3)                  # start from the same m sin i
    r = least_squares(dyn.residuals, np.clip(p, lo + 1e-9, hi - 1e-9), args=(data, ephem, False, inc_X, node_X),
                      bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    mutual = np.degrees(np.arccos(np.sin(np.radians(inc_X)) * np.cos(np.radians(node_X))))
    return {"m_b": m_b, "inc_X": inc_X, "node_X": node_X, "mutual_deg": mutual, "chi2": float(np.sum(r.fun**2)),
            "megno": dyn.megno(r.x, inc_X=inc_X, node_X=node_X), "m_X_earth": r.x[14],
            "e_b": r.x[2] ** 2 + r.x[3] ** 2, "e_X": r.x[12] ** 2 + r.x[13] ** 2, "P_X": r.x[10], "p": r.x.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workers", type=int, default=10)
    args = parser.parse_args()
    jobs = [(m_b, inc, node) for m_b in (8.0, 15.0, 25.0)
            for inc, node in ((90.0, 0.0), (88.0, 0.0), (85.0, 0.0), (80.0, 0.0), (70.0, 0.0), (60.0, 0.0),
                              (45.0, 0.0), (88.0, 20.0), (88.0, 45.0), (80.0, 30.0))]
    with ProcessPoolExecutor(args.workers) as pool:
        res = pd.DataFrame(list(pool.map(run, jobs)))
    res.to_csv(dyn.OUT / "inclination.csv", index=False)
    print(res.drop(columns="p").round(3).to_string(index=False))


if __name__ == "__main__":
    main()
