"""Kepler-603: which N-body solutions of kepler603_dynamics.py are acceptable, stable and testable.

    .venv/bin/python scripts/kepler603_solutions.py [--workers 10]

Reads results/kepler603/dynamics_grid.jsonl. Keeps solutions within
Delta chi^2 < --window x (reduced chi^2 of the best fit, default 4) of the best one (the
error bars are underestimated by ~sqrt(reduced chi^2)), the best one per 1 % in the
period of X, and for each:
  - stability: MEGNO from the grid run (< 2.2: regular, larger: chaotic);
  - radial-velocity semi-amplitude of the star due to X (m sin i);
  - predicted mid-times of c in TESS sector 74 and in 2026-2028.
Writes dynamics_solutions.csv, dynamics.png and dynamics_fit.png (best stable solution).
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ttvfast

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import kepler603_dynamics as dyn

OUT = dyn.OUT
BKJD_2026, BKJD_2029 = 6208.5, 7304.5          # 2026-01-01, 2029-01-01
TESS_S74 = (5479.9, 5506.6)


def long_times(p, t_end):
    planets, order = dyn.planets_from(p)
    dt = min(pl.period for pl in planets) / 30
    r = ttvfast.ttvfast(planets, dyn.M_STAR, dyn.T_START, dt, t_end)      # `total` is the end time
    idx, tt = np.array(r["positions"][0]), np.array(r["positions"][2])
    good = tt > dyn.T_START - 1
    return {"bcX"[order[i]]: np.sort(tt[good & (idx == i)]) for i in range(3)}


def rv_amplitude(mass_earth, period_d, e):
    """Stellar RV semi-amplitude [m/s]."""
    m = mass_earth * dyn.M_EARTH
    return 28.4329 / np.sqrt(1 - e**2) * (m / dyn.M_JUP) * (dyn.M_STAR + m) ** (-2 / 3) * (period_d / 365.25) ** (-1 / 3)


def evaluate(row):
    p = np.array(row["p"])
    chi2 = row["chi2"]
    t = long_times(p, BKJD_2029 + 300)
    c = t["c"]
    s74 = c[(c > TESS_S74[0] - 2) & (c < TESS_S74[1] + 2)]
    future = c[(c > BKJD_2026) & (c < BKJD_2029)]
    eX = p[12]**2 + p[13]**2
    return {"PX": p[10], "mX_earth": p[14], "eX": eX, "mb_earth": p[4], "mc_earth": p[9],
            "eb": p[2]**2 + p[3]**2, "ec": p[7]**2 + p[8]**2, "chi2": chi2, "n": row["n"],
            "megno": row["megno"], "K_X_ms": rv_amplitude(p[14], p[10], eX),
            "c_tess_s74": float(s74[0]) if len(s74) else np.nan, "c_2026_2028": future.tolist(), "p": p.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--window", type=float, default=4.0, help="Delta chi^2 window in units of the reduced chi^2")
    args = parser.parse_args()
    window = args.window
    g = pd.read_json(OUT / "dynamics_grid.jsonl", lines=True)
    g = g[g.chi2.notna()]
    best = g.chi2.min()
    dof = int(g.n.iloc[0]) - 15
    red = best / dof
    keep = g[g.chi2 < best + window * red].copy()
    # per 1% bin in PX, the best stable and the best chaotic one
    keep["bin"] = np.round(np.log([p[10] for p in keep.p]) / 0.01)
    keep["stable"] = keep.megno.between(1.0, 2.2)
    keep = keep.sort_values("chi2").drop_duplicates(["bin", "stable"])
    print(f"best chi2 {best:.0f} for {dof} dof (reduced {red:.1f}); {len(keep)} solutions within the window")
    with ProcessPoolExecutor(args.workers) as pool:
        sols = list(pool.map(evaluate, keep.to_dict("records")))
    s = pd.DataFrame(sols).sort_values("PX")
    s.to_csv(OUT / "dynamics_solutions.csv", index=False)
    cols = ["PX", "mX_earth", "eX", "mb_earth", "mc_earth", "eb", "ec", "chi2", "megno", "K_X_ms", "c_tess_s74"]
    print(s[cols].round(3).to_string(index=False))

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    ax = axes[0]
    ax.scatter(g.p.apply(lambda p: p[10]), g.chi2, s=4, color="0.75", label="all fits")
    st = s.megno.between(1.0, 2.2)
    ax.scatter(s.PX[st], s.chi2[st], s=18, color="#2a6fdb", label="acceptable, stable")
    ax.scatter(s.PX[~st], s.chi2[~st], s=18, marker="x", color="#d1495b", label="acceptable, chaotic")
    for x in (21.06 / 2, 21.06 * 2 / 3, 21.06 * 3 / 2, 21.06 * 2, 127.9 / 3, 127.9 / 2):
        ax.axvline(x, color="0.85", lw=0.8, zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(best * 0.9, best * 30)
    ax.set_xlabel("Period of the unseen planet [d]")
    ax.set_ylabel("chi^2")
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.scatter(s.PX[st], s.mX_earth[st] / 317.8, s=18, color="#2a6fdb")
    ax.scatter(s.PX[~st], s.mX_earth[~st] / 317.8, s=18, marker="x", color="#d1495b")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Period of the unseen planet [d]")
    ax.set_ylabel("m sin i [M_Jup]")
    ax = axes[2]
    data, ephem = dyn.load_data()
    tc, err = data["c"]
    T0, P = ephem["c"]
    for _, row in s[st].iterrows():
        t = long_times(np.array(row.p), BKJD_2029 + 300)["c"]
        n = np.round((t - T0) / P)
        ax.plot(t, (t - T0 - n * P) * 24, color="#2a6fdb", alpha=0.4, lw=0.8)
    n = np.round((tc - T0) / P)
    ax.errorbar(tc, (tc - T0 - n * P) * 24, yerr=err * 24, fmt="o", color="k", ms=3, zorder=5, label="Kepler")
    ax.axvspan(*TESS_S74, color="#e8a33d", alpha=0.3, label="TESS S74")
    ax.axvspan(BKJD_2026, BKJD_2029, color="0.9", label="2026-2028")
    ax.set_xlabel("Time [BKJD]")
    ax.set_ylabel("O - C of c [h]")
    ax.set_title("Kepler-603 c: stable solutions, forecast")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "dynamics.png", dpi=140)
    plot_fit(s[st].sort_values("chi2").iloc[0])


def plot_fit(row):
    """O-C of b and c with the best stable solution, against each planet's linear ephemeris."""
    data, ephem = dyn.load_data()
    t = long_times(np.array(row.p), 1800.0)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
    for ax, name in zip(axes, ("b", "c")):
        tc, err = data[name]
        T0, P = ephem[name]
        n = np.round((tc - T0) / P)
        ax.errorbar(tc, (tc - T0 - n * P) * 24, yerr=err * 24, fmt="o", ms=3, color="k", label="observed")
        mt = t[name]
        mt = mt[(mt > tc.min() - P) & (mt < tc.max() + P)]
        nm = np.round((mt - T0) / P)
        ax.plot(mt, (mt - T0 - nm * P) * 24, "-", color="#2a6fdb",
                label=f"N-body: X at {row.PX:.2f} d, {row.mX_earth / 317.8:.2f} M_Jup, e = {row.eX:.2f}")
        ax.set_title(f"Kepler-603 {name}")
        ax.set_xlabel("Time [BKJD]")
        ax.set_ylabel("O - C [h]")
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "dynamics_fit.png", dpi=140)


if __name__ == "__main__":
    main()
