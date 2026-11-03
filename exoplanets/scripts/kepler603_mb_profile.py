"""Kepler-603: refit the stable N-body solutions with the mass of b fixed at several values.

    .venv/bin/python scripts/kepler603_mb_profile.py

The transit times do not pin down the mass of b; this shows how chi^2 and the
stability (MEGNO) of each solution change with it. Needs dynamics_solutions.csv.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares
import kepler603_dynamics as dyn

def run(args):
    PX0, mb = args
    data, ephem = dyn.load_data()
    s = pd.read_csv(dyn.OUT / "dynamics_solutions.csv"); s = s[s.megno.between(1.0, 2.2)]
    row = s.iloc[np.argmin(np.abs(s.PX - PX0))]
    p = np.array(json.loads(row.p))
    lo, hi = map(np.array, dyn.bounds(PX0))
    lo[4], hi[4] = mb - 1e-6, mb + 1e-6
    p[4] = mb
    r = least_squares(dyn.residuals, np.clip(p, lo + 1e-9, hi - 1e-9), args=(data, ephem, False), bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    return PX0, mb, float(np.sum(r.fun**2)), dyn.megno(r.x), r.x[14], r.x[2]**2 + r.x[3]**2

if __name__ == "__main__":
    jobs = [(PX, mb) for PX in (62.85, 31.73) for mb in (3.0, 8.0, 15.0, 25.0, 40.0)]
    with ProcessPoolExecutor(10) as ex:
        for PX, mb, chi2, meg, mX, eb in ex.map(run, jobs):
            print(f"PX {PX}  m_b {mb:5.1f}: chi2 {chi2:7.1f}  megno {meg:7.2f}  m_X {mX:6.1f}  e_b {eb:.3f}")
