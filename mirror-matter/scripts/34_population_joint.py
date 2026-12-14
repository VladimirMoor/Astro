"""Joint test over age bins instead of Bonferroni (follow-up to script 32).

Script 32 gives a population limit as min_i f_max,i / w_i at CL 1 - 0.05/k. This is valid but
ignores that the age bins are tested together: a population whose nuggets are spread over the
CMD may be excluded by the summed counts even if no single bin excludes it.

The background is not modelled (we never subtract stars or white dwarfs), so a likelihood
with a free non-negative background in each CMD box reduces to a set of one-sided Poisson
tests. We use all contiguous groups of age bins J = {a..b} (neighbouring ages sit next to each
other on the CMD track):

  S_J(f) = f * sum_{i in J} w_i * rho_DM / M_MS * V_eff,i     expected mirror stars in group J
  N_J    = observed sources in the union of the CMD boxes of J (each with its own horizon)
  p_J    = P(Poisson(S_J) <= N_J)
  t      = min_J p_J

f is excluded if t <= alpha*(f), where alpha*(f) is the 5% quantile of t simulated with no
background and n_i ~ Poisson(f s_i) nuggets in bin i, using N_J -> sum_{i in J} n_i. Any background
or nugget of another bin landing in the union only raises N_J and p_J, so the background-free
simulation is the least favourable case and the coverage is >= 95% (up to Monte Carlo noise;
alpha* is never set below the Bonferroni value 0.05/m for the m groups, which is always valid).
The upper limit is found by bisection in log f.

Populations: as in script 32, plus disk_24 (0.5 Gyr bins) to check that the joint test does
not depend on the bin width (Bonferroni does).

Output: data/population_joint.csv, figures/population_joint.png
"""
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.special import pdtr

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

pop32 = __import__("32_population")

POPS = dict(pop32.POPS)
POPS["disk_24"] = [(t / 2 + 0.25, 1 / 24) for t in range(24)]
RHOS = pop32.RHOS
NSIM = 4000
ALPHA = 0.05


def in_boxes(points):
    """Union of CMD boxes (each with its own distance horizon): (faint mask, bright mask)."""
    mf = np.zeros(len(counts.MGo), bool)
    mb = np.zeros(len(counts.HN), bool)
    for MG, BR in points:
        mf |= (np.abs(counts.BRo - BR) < counts.DBR) & (np.abs(counts.MGo - MG) < counts.DMG) \
            & (counts.Do < counts.dmax(MG))
        if MG - counts.DMG < 14.0:
            mb |= (np.abs(counts.HC - BR) < counts.DBR) & (np.abs(counts.HM - MG) < counts.DMG)
    return mf, mb


def setup(bins, track):
    """Per-bin expected count per unit f (s_i), the contiguous groups and their observed N_J."""
    lm, mg, br, rho = track
    pts, s = [], []
    for tau, w in bins:
        logM = np.log10(1e16 / float(rho) * tau)
        if not (lm.min() <= logM <= lm.max()):
            continue
        MG, BR = np.interp(logM, lm, mg), np.interp(logM, lm, br)
        pts.append((MG, BR, tau))
        s.append(w * counts.RHO_DM / counts.M_MS * counts.volume(MG, BR, complete=True))
    k = len(pts)
    if k == 0:
        return None
    groups = [(a, b) for a in range(k) for b in range(a, k)]
    masks = [in_boxes([(p[0], p[1])]) for p in pts]
    N = []
    for a, b in groups:
        mf = np.logical_or.reduce([masks[i][0] for i in range(a, b + 1)])
        mb = np.logical_or.reduce([masks[i][1] for i in range(a, b + 1)])
        N.append(int(mf.sum() + counts.HN[mb].sum()))
    return dict(s=np.array(s), pts=pts, groups=groups, N=np.array(N))


def group_sum(x, groups):
    """x[..., k] -> sums over contiguous groups [..., m]."""
    c = np.concatenate([np.zeros(x.shape[:-1] + (1,)), np.cumsum(x, axis=-1)], axis=-1)
    a = np.array([g[0] for g in groups])
    b = np.array([g[1] for g in groups]) + 1
    return c[..., b] - c[..., a]


def excluded(f, d, rng_seed=1):
    lam = f * d["s"]
    SJ = group_sum(lam, d["groups"])
    t_obs = pdtr(d["N"], SJ).min()
    m = len(d["groups"])
    if m == 1:
        return t_obs <= ALPHA, t_obs, ALPHA
    rng = np.random.default_rng(rng_seed)
    n = rng.poisson(lam, size=(NSIM, len(lam)))
    t_sim = pdtr(group_sum(n, d["groups"]), SJ).min(axis=1)
    # t is discrete (many ties): the threshold is the largest attained value v with P(t <= v) <= alpha
    v, c = np.unique(t_sim, return_counts=True)
    ok = v[np.cumsum(c) / NSIM <= ALPHA]
    a_mc = ok.max() if len(ok) else 0.0
    alpha = max(a_mc, ALPHA / m)
    return t_obs <= alpha, t_obs, alpha


def f_limit(d, lo=-8.0, hi=5.0, it=30):
    if not excluded(10**hi, d)[0]:
        return np.inf, np.nan
    if excluded(10**lo, d)[0]:
        return 10**lo, np.nan
    for _ in range(it):
        mid = (lo + hi) / 2
        if excluded(10**mid, d)[0]:
            hi = mid
        else:
            lo = mid
    return 10**hi, excluded(10**hi, d)[2]


def main():
    rows = []
    for rho in RHOS:
        tr = pop32.xi_tracks(rho)
        for xi, (lm, mg, br) in tr.items():
            for pop, bins in POPS.items():
                d = setup(bins, (lm, mg, br, rho))
                f, a = (np.inf, np.nan) if d is None else f_limit(d)
                rows.append(dict(rho_core=float(rho), logxi=xi, eps=np.sqrt(10**xi / 0.45), pop=pop,
                                 f_joint=f, alpha=a, k=0 if d is None else len(d["s"]),
                                 N_all=-1 if d is None else int(d["N"][-1 if len(d["s"]) == 1 else
                                                                      d["groups"].index((0, len(d["s"]) - 1))])))
        print(f"rho={rho} done", flush=True)
    R = pd.DataFrame(rows)
    B = pd.read_csv("data/population_limits.csv")[["rho_core", "logxi", "pop", "f_max"]]
    R = R.merge(B.rename(columns={"f_max": "f_bonf"}), on=["rho_core", "logxi", "pop"], how="left")
    R.to_csv("data/population_joint.csv", index=False)
    return R


def summary(R):
    for (rho, pop), g in R.groupby(["rho_core", "pop"], sort=False):
        g = g[np.isfinite(g.f_joint)]
        if not len(g):
            continue
        b = g.loc[g.f_joint.idxmin()]
        c1, c2 = g[g.f_joint < 1], g[g.f_joint < 0.01]
        s = f"f<1 eps {c1.eps.min():.1e}-{c1.eps.max():.1e}" if len(c1) else "f<1 nowhere"
        s += f"; f<1% eps {c2.eps.min():.1e}-{c2.eps.max():.1e}" if len(c2) else "; f<1% nowhere"
        r = (g.f_joint / g.f_bonf).replace([np.inf, -np.inf], np.nan).dropna()
        rb = f"; joint/bonf median {r.median():.2f} min {r.min():.2f}" if len(r) else ""
        bb = g.f_bonf.min() if "f_bonf" in g and g.f_bonf.notna().any() else np.nan
        print(f"rho={rho:6.2f} {pop:9s}: {s}; best joint {b.f_joint:.1e} (bonf {bb:.1e}){rb}")


def plot(R):
    fig, axes = plt.subplots(1, len(RHOS), figsize=(20, 4.5), sharey=True)
    style = {"single_10": "tab:green", "halo": "tab:red", "disk": "k", "disk_24": "tab:purple"}
    for ax, rho in zip(axes, RHOS):
        for pop, c in style.items():
            g = R[(R.rho_core == float(rho)) & (R["pop"] == pop)].sort_values("eps")
            gj = g[np.isfinite(g.f_joint)]
            if len(gj):
                ax.plot(gj.eps, gj.f_joint, "-", color=c, marker="o", ms=3, label=f"{pop} joint")
            gb = g[np.isfinite(g.f_bonf)] if pop != "disk_24" else g.iloc[:0]
            if len(gb) and pop in ("halo", "disk"):
                ax.plot(gb.eps, gb.f_bonf, ":", color=c, label=f"{pop} Bonferroni")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axhline(1, color="grey", ls=":")
        ax.set_ylim(1e-5, 1e3)
        ax.set_title(f"ρ_core = {rho} ρ☉")
        ax.set_xlabel("ε")
    axes[0].set_ylabel("95% upper limit on f (M_MS = 1 M☉)")
    axes[0].legend(fontsize=7)
    plt.suptitle("Optically thin nuggets: joint test over age bins vs Bonferroni (Gaia DR4 100 pc, with efficiency)")
    plt.tight_layout()
    plt.savefig("figures/population_joint.png", dpi=120)
    print("saved figures/population_joint.png")


if __name__ == "__main__":
    R = main()
    summary(R)
    plot(R)
