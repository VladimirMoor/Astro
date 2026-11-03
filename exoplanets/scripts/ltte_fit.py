"""Light-travel-time (third body) fit to Kepler + TESS eclipse times of one binary.

    .venv/bin/python scripts/ltte_fit.py results/fp_ss_shallow/K00190.01 [--tess tess_sectors.csv]

Model: tc = T0 + P*E + LTTE(t), with the LTTE of an eccentric outer orbit
(Irwin 1952): A / sqrt(1 - e^2 cos^2 w) * [(1 - e^2) / (1 + e cos v) * sin(v + w) + e sin w].
A grid over the outer period P3 is fitted (the other parameters by least
squares from several starts), which shows how well P3 is pinned down.
Writes <dir>/ltte_fit.json and <dir>/oc_kepler_tess.png.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

C_AU_PER_DAY = 173.1446                # speed of light, au/day


def ltte(t, P3, A, e, w, tau):
    """Delay [days] for times t; A = a12 sin i / c [days]."""
    M = 2 * np.pi * (t - tau) / P3
    E = M.copy()
    for _ in range(30):                                     # Kepler's equation
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    v = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return A / np.sqrt(1 - e**2 * np.cos(w) ** 2) * ((1 - e**2) / (1 + e * np.cos(v)) * np.sin(v + w) + e * np.sin(w))


def load(target_dir, tess_name):
    s = json.loads((target_dir / "summary.json").read_text())
    k = pd.read_csv(target_dir / "transit_times.csv")
    k = k[k.flag == "ok"]
    data = [pd.DataFrame({"epoch": k.epoch, "tc": k.tc, "err": k.tc_err, "source": "Kepler"})]
    tess_path = target_dir / tess_name
    if tess_path.exists():
        t = pd.read_csv(tess_path)
        if "err_min" in t:                                  # combined seasons
            t = pd.DataFrame({"epoch": t.epoch, "tc": t.tc, "err": t.err_min / 1440})
        else:                                               # per sector; one pipeline per sector
            t = t[np.isfinite(t.offset_err)].sort_values("author").drop_duplicates("sector")
            t = pd.DataFrame({"epoch": t.epoch, "tc": t.tc, "err": t.offset_err})
        t["source"] = "TESS"
        data.append(t)
    return s, pd.concat(data, ignore_index=True)


def fit(d, P_guess, P3_grid, e_max=0.9):
    """Best LTTE solution per trial P3: returns list of (P3, chi2, params)."""
    x, y, err = d.epoch.values, d.tc.values, d.err.values
    out = []
    for P3 in P3_grid:
        best = None
        for tau0 in np.linspace(0, P3, 4, endpoint=False):
            for e0, w0 in ((0.1, 0.5), (0.4, 2.5), (0.6, 4.5)):
                def resid(p):
                    T0, P, A, e, w, tau = p
                    return (y - (T0 + P * x + ltte(y, P3, A, e, w, tau))) / err
                p0 = [y[0] - P_guess * x[0], P_guess, 2 / 1440, e0, w0, tau0]
                lo = [-np.inf, P_guess * 0.999, 0, 0, -np.pi, -np.inf]
                hi = [np.inf, P_guess * 1.001, 1.0, e_max, 3 * np.pi, np.inf]
                try:
                    r = least_squares(resid, p0, bounds=(lo, hi), x_scale=[1e-3, 1e-6, 1e-3, 0.1, 0.5, P3 / 10])
                except ValueError:
                    continue
                chi2 = np.sum(r.fun**2)
                if best is None or chi2 < best[0]:
                    best = (chi2, r.x)
        out.append((P3, best[0], best[1]))
    return out


def main(target_dir, tess_name, p3_min, p3_max):
    target_dir = Path(target_dir)
    s, d = load(target_dir, tess_name)
    P = s["period"]
    grid = np.geomspace(p3_min, p3_max, 60)
    res = fit(d, P, grid)
    chi = np.array([r[1] for r in res])
    i = int(np.argmin(chi))
    P3, chi2, (T0, Pfit, A, e, w, tau) = res[i]
    n = len(d)
    # linear-ephemeris-only fit for comparison
    x, y, err = d.epoch.values, d.tc.values, d.err.values
    W = 1 / err**2
    Am = np.vstack([np.ones_like(x), x]).T
    lin = np.linalg.solve(Am.T @ (Am * W[:, None]), Am.T @ (W * y))
    chi2_lin = np.sum(((y - Am @ lin) / err) ** 2)
    asini = A * C_AU_PER_DAY                                # au
    f_m = asini**3 / (P3 / 365.25) ** 2                     # solar masses
    ok_range = grid[chi <= chi2 + max(1.0, chi2 / (n - 7))]  # Delta chi^2 = 1 (scaled by reduced chi^2)
    result = {"n_kepler": int((d.source == "Kepler").sum()), "n_tess": int((d.source == "TESS").sum()),
              "P3_days": P3, "P3_range_days": [float(ok_range.min()), float(ok_range.max())],
              "A_min": A * 1440, "e": e, "omega_rad": w, "tau_bkjd": tau, "P_binary": Pfit,
              "chi2": chi2, "chi2_linear": chi2_lin, "dof": n - 7, "a12_sini_au": asini, "mass_function_msun": f_m}
    (target_dir / "ltte_fit.json").write_text(json.dumps(result, indent=2, default=float))
    print(json.dumps(result, indent=2, default=float))

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 4.6), gridspec_kw={"width_ratios": [2.3, 1]})
    oc = (y - (T0 + Pfit * x)) * 1440
    for src, color in (("Kepler", "#2a6fdb"), ("TESS", "#d1495b")):
        m = d.source.values == src
        ax.errorbar(y[m], oc[m], yerr=err[m] * 1440, fmt="o", ms=3 if src == "Kepler" else 6, color=color,
                    ecolor=color, alpha=0.8, label=f"{src} ({m.sum()})")
    tt = np.linspace(y.min() - 100, y.max() + 100, 3000)
    ax.plot(tt, ltte(tt, P3, A, e, w, tau) * 1440, color="k", lw=1.2,
            label=f"third body: P3 = {P3:.0f} d, A = {A * 1440:.1f} min, e = {e:.2f}")
    ax.set_xlabel("Time [BKJD]")
    ax.set_ylabel("O - C [min]")
    ax.set_title(f"{s['name']}: eclipse times, Kepler + TESS")
    ax.legend(fontsize=8)
    ax2.plot(grid, chi, "o-", ms=3)
    ax2.axhline(chi2_lin, color="0.5", ls="--", label="no third body")
    ax2.set_xscale("log")
    ax2.set_xlabel("Outer period P3 [d]")
    ax2.set_ylabel("chi^2 of the best fit")
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(target_dir / "oc_kepler_tess.png", dpi=140)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("target_dir")
    parser.add_argument("--tess", default="tess_sectors.csv")
    parser.add_argument("--p3", nargs=2, type=float, default=[100, 10000], help="outer period grid range, days")
    args = parser.parse_args()
    main(args.target_dir, args.tess, *args.p3)
