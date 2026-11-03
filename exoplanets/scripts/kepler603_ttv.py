"""Kepler-603 b and c: O-C with a common super-period, and the perturber mass it implies.

    .venv/bin/python scripts/kepler603_ttv.py

Uses results/kepler603/K00564.0{1,2}/transit_times.csv (scripts/run_sample.py
samples/kepler603.csv --name kepler603). For each trial super-period both O-C are
fitted with a line plus a sinusoid (own amplitude and phase), which shows whether
one perturber with one super-period can explain both. The mass needed for b's TTV
is estimated with the near-resonance formulae of Lithwick, Xie & Wu (2012) for a
perturber near a first-order resonance with zero free eccentricity (free
eccentricity lowers it). Writes results/kepler603/ttv_fit.json and oc_bc.png.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "kepler603"
M_STAR = 1.1                                       # Msun (TICv8 1.05, Fulton & Petigura 2018 1.24)
M_JUP = 1 / 1047.6
F_G = {2: (-1.190, 0.428), 3: (-2.025, 2.484), 4: (-2.840, 3.283), 5: (-3.650, 4.084)}   # Lithwick+2012


def load(name):
    t = pd.read_csv(OUT / name / "transit_times.csv")
    t = t[(t.flag == "ok") & np.isfinite(t.tc_err)]
    return t.epoch.values.astype(float), t.tc.values, t.tc_err.values


def fit(x, y, e, Ps):
    cols = [np.ones_like(x), x] + ([np.sin(2 * np.pi * y / Ps), np.cos(2 * np.pi * y / Ps)] if Ps else [])
    A = np.column_stack(cols)
    W = 1 / e**2
    c = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * y))
    return c, float(np.sum(((y - A @ c) / e) ** 2))


def main():
    b, c = load("K00564.01"), load("K00564.02")
    grid = np.geomspace(1500, 20000, 400)
    chi_b = np.array([fit(*b, P)[1] for P in grid])
    chi_c = np.array([fit(*c, P)[1] for P in grid])
    joint = chi_b / (len(b[0]) - 4) + chi_c / (len(c[0]) - 4)
    i = int(np.argmin(chi_b))
    ok_b = grid[chi_b < chi_b[i] * (1 + 9 / (len(b[0]) - 4))]
    Ps = grid[i]
    cb, _ = fit(*b, Ps)
    cc, chi_c_at = fit(*c, Ps)
    amp_b = np.hypot(cb[2], cb[3])

    Pb = cb[1]
    masses = {}
    for j, (f, g) in F_G.items():
        rng = []
        for P in ok_b:
            V = np.hypot(*fit(*b, P)[0][2:])
            outer = V * np.pi * j ** (2 / 3) * (j - 1) ** (1 / 3) * (Pb * j / (j - 1)) / (j * P) / (Pb * abs(f))
            inner = V * np.pi * j * (Pb / (j * P)) / (Pb * abs(g))
            rng.append((outer, inner))
        rng = np.array(rng) * M_STAR / M_JUP
        masses[f"{j}:{j-1}"] = {"outer_period_d": Pb * j / (j - 1), "outer_mass_mjup": [rng[:, 0].min(), rng[:, 0].max()],
                                "inner_period_d": Pb * (j - 1) / j, "inner_mass_mjup": [rng[:, 1].min(), rng[:, 1].max()]}
    result = {"b": {"n": len(b[0]), "super_period_best_d": Ps, "super_period_range_d": [ok_b.min(), ok_b.max()],
                    "semi_amplitude_h": amp_b * 24, "chi2": float(chi_b[i]), "dof": len(b[0]) - 4,
                    "chi2_linear": fit(*b, None)[1]},
              "c": {"n": len(c[0]), "semi_amplitude_h_at_b_super_period": float(np.hypot(cc[2], cc[3]) * 24),
                    "chi2_at_b_super_period": chi_c_at, "dof": len(c[0]) - 4, "chi2_linear": fit(*c, None)[1]},
              "perturber_mass_zero_free_ecc": masses, "m_star": M_STAR}
    (OUT / "ttv_fit.json").write_text(json.dumps(result, indent=2, default=float))
    print(json.dumps(result, indent=2, default=float))

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.4), gridspec_kw={"width_ratios": [1.4, 1.4, 1]})
    tt = np.linspace(100, 1650, 1000)
    for ax, (x, y, e), cf, label, scale, unit in ((axes[0], b, cb, "Kepler-603 b (21.1 d)", 24, "h"),
                                                (axes[1], c, cc, "Kepler-603 c (127.9 d)", 1440, "min")):
        # against the best straight line: over part of a cycle the line and the sinusoid trade slope
        lin, _ = fit(x, y, e, None)
        ax.errorbar(y, (y - lin[0] - lin[1] * x) * scale, yerr=e * scale, fmt="o", ms=4, color="#2a6fdb")
        xt = (tt - lin[0]) / lin[1]
        model = cf[0] + cf[1] * xt + cf[2] * np.sin(2 * np.pi * tt / Ps) + cf[3] * np.cos(2 * np.pi * tt / Ps)
        ax.plot(tt, (model - lin[0] - lin[1] * xt) * scale, color="#d1495b",
                label=f"line + sinusoid, super-period {Ps:.0f} d")
        ax.set_title(label)
        ax.set_xlabel("Time [BKJD]")
        ax.set_ylabel(f"O - C [{unit}]")
        ax.legend(fontsize=8)
    axes[2].plot(grid, chi_b / (len(b[0]) - 4), label="b")
    axes[2].plot(grid, chi_c / (len(c[0]) - 4), label="c")
    axes[2].set_xscale("log")
    axes[2].set_yscale("log")
    axes[2].set_xlabel("Super-period [d]")
    axes[2].set_ylabel("chi^2 / dof")
    axes[2].legend()
    fig.tight_layout()
    fig.savefig(OUT / "oc_bc.png", dpi=140)


if __name__ == "__main__":
    main()
