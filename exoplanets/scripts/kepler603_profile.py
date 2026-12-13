"""Profile likelihood of the Kepler-603 N-body fit in the mass of X and in sqrt(e_b) cos w_b, without the
+-0.4 bound on sqrt(e_b) cos w_b that truncated the emcee posterior (kepler603_mcmc.py, tag _v2).

    .venv/bin/python scripts/kepler603_profile.py mX down|up     # writes profile_mX_<dir>.json
    .venv/bin/python scripts/kepler603_profile.py secw            # writes profile_secw_b.json
    .venv/bin/python scripts/kepler603_profile.py branch          # m_X 80-240 re-fitted from the other branch
    .venv/bin/python scripts/kepler603_profile.py summary         # intervals from the lower envelope

Objective: chi^2 of all transit times with no per-planet line removed (the MCMC likelihood at f = 1) plus the
density prior on the transit duration of b, ((ratio - 1.2) / 0.25)^2. The fixed parameter is stepped away
from the MCMC best fit and the other 14 are re-optimised (scipy least_squares, bounded, warm start from the
previous step). Local optimisation only gives an upper bound on the true profile, so the summary takes the
lower envelope of both profiles in the (m_X, chi^2) plane. Intervals: Delta chi^2 <= k^2 f^2 with
f = exp(ln_f) = 1.64 at the MCMC maximum (median ln_f 0.495), the common error factor of the likelihood.
MEGNO (1e5 orbits of b) is recorded at every step.
"""

import json
import os
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("K603_DENSITY_RATIO", "1.2")
os.environ.setdefault("K603_DENSITY_ERR", "0.25")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_mcmc as mc  # noqa: E402

dyn = mc.dyn
OUT = mc.OUT
F_V2 = 1.64
M_SCALE = 1.24 / 1.1          # masses fitted at M* = 1.1, quoted at M* = 1.24
GRIDS = {"down": [360, 330, 300, 270, 240, 210, 180, 150, 125, 100, 80, 60, 45, 30],
         "up": [390, 420, 460, 500, 550, 620, 700]}
SECW = {"up": [0.39, 0.40, 0.42, 0.45, 0.48, 0.52, 0.56, 0.6, 0.65, 0.7], "down": [0.37, 0.35, 0.32, 0.28, 0.24]}


def best_v2():
    z = np.load(OUT / "mcmc_chain_v2.npz")
    lp = z["log_prob"]
    return z["chain"][np.unravel_index(np.argmax(lp), lp.shape)][:15]


def objective(p):
    eb = p[2] ** 2 + p[3] ** 2
    n = sum(len(d[0]) for d in mc.DATA.values())
    if eb >= 0.9 or p[7] ** 2 + p[8] ** 2 >= 0.9 or p[12] ** 2 + p[13] ** 2 >= 0.9:
        return np.full(n + 1, 1e3)
    ratio = ((1 + eb * p[3] / np.sqrt(eb)) / np.sqrt(1 - eb**2)) ** 3
    return np.append(dyn.residuals(p, mc.DATA, mc.EPHEM, False), (ratio - 1.2) / 0.25)


def profile(index, values, start):
    from scipy.optimize import least_squares
    lo, hi = np.delete(mc.LO[:15], index), np.delete(mc.HI[:15], index)
    free = np.delete(np.arange(15), index)
    for k in (2, 3):                                     # sqrt(e_b) cos/sin w_b: +-0.8
        if k in free:
            j = int(np.where(free == k)[0][0])
            lo[j], hi[j] = -0.8, 0.8
    q, rows = np.delete(start, index), []
    for v in values:
        q = np.clip(q, lo + 1e-9, hi - 1e-9)
        fit = least_squares(lambda x: objective(np.insert(x, index, v)), q, bounds=(lo, hi), x_scale="jac",
                            max_nfev=4000)
        q = fit.x
        p = np.insert(q, index, v)
        row = {"chi2": 2 * fit.cost, "m_X": p[14], "m_X_jup": p[14] * dyn.M_EARTH / dyn.M_JUP,
               "secw_b": p[2], "e_b": p[2] ** 2 + p[3] ** 2, "w_b": float(np.degrees(np.arctan2(p[3], p[2]))),
               "e_c": p[7] ** 2 + p[8] ** 2, "e_X": p[12] ** 2 + p[13] ** 2, "P_X": p[10], "m_b": p[4],
               "m_c": p[9], "megno": dyn.megno(p), "p": list(map(float, p))}
        print({k: round(float(x), 3) for k, x in row.items() if k != "p"}, flush=True)
        rows.append(row)
    return rows


def summary():
    rows = []
    for name in ("profile_mX_down.json", "profile_mX_up.json", "profile_secw_b.json", "profile_mX_branch.json"):
        rows += json.loads((OUT / name).read_text())
    m = np.array([r["m_X"] for r in rows])
    chi2 = np.array([r["chi2"] for r in rows])
    order = np.argsort(m)
    m, chi2 = m[order], chi2[order]
    env = np.array([chi2[(m >= x * 0.97) & (m <= x * 1.03)].min() for x in m])   # lower envelope
    c0 = env.min()
    out = {"chi2_min": float(c0), "m_X_best": float(m[np.argmin(env)]), "f": F_V2, "intervals": {}}
    grid = np.linspace(m.min(), m.max(), 4000)
    dchi = np.interp(grid, m, env - c0) / F_V2**2
    for k in (1, 2):
        inside = grid[dchi <= k**2]
        lo_e, hi_e = inside.min(), inside.max()
        out["intervals"][f"{k}sigma_m_X_earth_Mstar1.1"] = [float(lo_e), float(hi_e)]
        out["intervals"][f"{k}sigma_m_X_jup_Mstar1.24"] = [float(lo_e * dyn.M_EARTH / dyn.M_JUP * M_SCALE),
                                                         float(hi_e * dyn.M_EARTH / dyn.M_JUP * M_SCALE)]
    out["envelope"] = [{"m_X": float(a), "dchi2_over_f2": float((b - c0) / F_V2**2)} for a, b in zip(m, env)]
    (OUT / "profile_summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "envelope"}, indent=1))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "mX":
        d = sys.argv[2]
        rows = profile(14, GRIDS[d], best_v2())
        (OUT / f"profile_mX_{d}.json").write_text(json.dumps(rows, indent=1))
    elif what == "branch":
        # At m_X = 125-180 the m_X profile stayed on a low-e_b local optimum. Re-fit at fixed m_X from the points
        # of the secw profile (e_b 0.27-0.51) and, for 80 and 100, from the m_X = 125 point: e_b 0.24-0.55.
        prof = json.loads((OUT / "profile_secw_b.json").read_text())
        down = json.loads((OUT / "profile_mX_down.json").read_text())
        src = {240: (prof, 238), 210: (prof, 210), 180: (prof, 168), 150: (prof, 141), 125: (prof, 120),
               100: (down, 125), 80: (down, 125)}
        rows = []
        for m in sorted(src):
            r0 = min(src[m][0], key=lambda r: abs(r["m_X"] - src[m][1]))
            rows += profile(14, [float(m)], np.array(r0["p"]))
        (OUT / "profile_mX_branch.json").write_text(json.dumps(rows, indent=1))
    elif what == "secw":
        rows = profile(2, SECW["up"], best_v2()) + profile(2, SECW["down"], best_v2())
        (OUT / "profile_secw_b.json").write_text(json.dumps(rows, indent=1))
    else:
        summary()
