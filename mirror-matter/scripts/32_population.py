"""Mirror-star populations instead of a single age: limits on f for optically thin nuggets
(Armstrong+2023 corrected tables) with the GCNS-based selection efficiency (script 31).

Captured nugget mass grows linearly with age, M = 1e16 g (rho_sun/rho_core)(tau/1 Gyr)
(Armstrong+2023 Eq. 7), so a population with an age spread puts its nuggets at
different points of the CMD. For an age distribution split into k bins with
weights w_i, the expected number of mirror stars in bin i's CMD box is
f * w_i * rho_DM/M_MS * V_eff,i. Each bin gives a valid upper limit
f < f_max,i(CL_i) / w_i; we take the minimum over bins with a Bonferroni-corrected
CL_i = 1 - 0.05/k, so the combined limit keeps >= 95% coverage.

Populations
  single_1   all mirror stars 1 Gyr old (reference; same as script 17 but with efficiency)
  single_10  all 10 Gyr old
  disk       constant formation rate over 0-12 Gyr (12 bins of 1 Gyr)
  halo       ages uniform in 10-12 Gyr (2 bins)

Mass: M_MS enters only through the number density, f_max proportional to M_MS
(models are for Sun-like mirror stars; see REPORT for what this does not cover).

Output: data/population_limits.csv, figures/population_limits.png
"""
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

lim = __import__("17_epsilon_limit")

POPS = {
    "single_1": [(1.0, 1.0)],
    "single_10": [(10.0, 1.0)],
    "disk": [(t + 0.5, 1 / 12) for t in range(12)],
    "halo": [(10.5, 0.5), (11.5, 0.5)],
}
RHOS = ["0.01", "0.1", "1", "10", "100"]


def xi_tracks(rho):
    """For each 0.5-dex xi bin: arrays (logM, M_G, BP-RP) sorted by mass."""
    m = lim.models(rho)
    out = {}
    for xi in np.arange(np.floor(m.Xi.min() * 2) / 2, m.Xi.max() + 0.01, 0.5):
        b = m[np.abs(m.Xi - xi) < 0.26].sort_values("Mass")
        if len(b) >= 2:
            out[round(xi, 2)] = (b.Mass.values, b.G.values, b["Gbp-Grp"].values)
    return out


def main(complete=True):
    rows = []
    for rho in RHOS:
        tr = xi_tracks(rho)
        for xi, (lm, mg, br) in tr.items():
            for pop, bins in POPS.items():
                k = len(bins)
                cl = 1 - 0.05 / k
                best, detail = np.inf, None
                for tau, w in bins:
                    logM = np.log10(1e16 / float(rho) * tau)
                    if not (lm.min() <= logM <= lm.max()):
                        continue
                    MG, BR = np.interp(logM, lm, mg), np.interp(logM, lm, br)
                    f, n = counts.f_max(MG, BR, cl=cl, complete=complete)
                    if f / w < best:
                        best, detail = f / w, (tau, MG, BR, n)
                rows.append(dict(rho_core=float(rho), logxi=xi, eps=np.sqrt(10**xi / 0.45),
                                 pop=pop, f_max=best,
                                 tau_best=detail[0] if detail else np.nan,
                                 MG=detail[1] if detail else np.nan,
                                 BR=detail[2] if detail else np.nan,
                                 n_obs=detail[3] if detail else -1))
    R = pd.DataFrame(rows)
    R.to_csv("data/population_limits.csv", index=False)
    return R


def summary(R):
    for (rho, pop), g in R.groupby(["rho_core", "pop"], sort=False):
        g = g[np.isfinite(g.f_max)]
        if not len(g):
            print(f"rho={rho:6.2f} {pop:9s}: no model in mass range")
            continue
        b = g.loc[g.f_max.idxmin()]
        c1, c2 = g[g.f_max < 1], g[g.f_max < 0.01]
        s = f"f<1 eps {c1.eps.min():.1e}-{c1.eps.max():.1e}" if len(c1) else "f<1 nowhere"
        s += f"; f<1% eps {c2.eps.min():.1e}-{c2.eps.max():.1e}" if len(c2) else "; f<1% nowhere"
        print(f"rho={rho:6.2f} {pop:9s}: {s}; best {b.f_max:.1e} at eps {b.eps:.1e} "
              f"(age {b.tau_best:.1f} Gyr, M_G {b.MG:.1f}, BR {b.BR:.2f}, N {int(b.n_obs)})")


def plot(R):
    fig, axes = plt.subplots(1, len(RHOS), figsize=(20, 4.5), sharey=True)
    style = {"single_1": ("tab:blue", "-"), "single_10": ("tab:green", "-"),
             "disk": ("k", "-"), "halo": ("tab:red", "--")}
    for ax, rho in zip(axes, RHOS):
        for pop, (c, ls) in style.items():
            g = R[(R.rho_core == float(rho)) & (R["pop"] == pop) & np.isfinite(R.f_max)].sort_values("eps")
            if len(g):
                ax.plot(g.eps, g.f_max, ls, color=c, marker="o", ms=3, label=pop)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axhline(1, color="grey", ls=":")
        ax.set_ylim(1e-5, 1e3)
        ax.set_title(f"ρ_core = {rho} ρ☉")
        ax.set_xlabel("ε")
    axes[0].set_ylabel("95% upper limit on f (M_MS = 1 M☉)")
    axes[0].legend(fontsize=8)
    plt.suptitle("Optically thin nuggets, Gaia DR4 100 pc with GCNS selection efficiency: "
                 "single ages vs populations (Bonferroni-combined age bins)")
    plt.tight_layout()
    plt.savefig("figures/population_limits.png", dpi=120)
    print("saved figures/population_limits.png")


if __name__ == "__main__":
    R = main()
    summary(R)
    plot(R)
