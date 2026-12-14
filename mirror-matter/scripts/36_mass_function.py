"""Mirror-star mass function instead of Sun-like mirror stars only (optically thin nuggets).

In Armstrong+2023 (arXiv:2311.18086) the mirror star enters only through its core:
  heating  Gamma_H ~ (rho_core/rho_core,sun) xi,  rho_core,sun = 160 g/cm^3          (Eq. 4)
  xi ~ 0.45 eps^2 (alpha_D/alpha) (1.5e7 K / T_core)^(1/2)                              (Eq. 5)
  nugget mass from geometric capture M ~ 1e16 g (rho_core,sun/rho_core)(tau/1 Gyr)     (Eq. 7)
and the number of mirror stars per unit dark-matter mass is 1/<M_MS>.
Assumption (ours, not the paper's): a mirror star of mass m has the central density and temperature of an
ordinary main-sequence star of that mass. Values: Chabrier & Baraffe (1997, A&A 327, 1039), Table 2,
[M/H] = 0, at 1 and 10 Gyr, for 0.1-0.8 M_sun; 1 M_sun = present Sun (rho_c = 150 g/cm^3, T_c = 1.57e7 K).
Mirror physics may differ (e.g. a helium-rich mirror sector makes denser, hotter cores); see REPORT.

Population: Chabrier (2003) single-star lognormal IMF, 0.1-1.0 M_sun (stars above 1 M_sun are left out:
dead at 10 Gyr, no central values here), number-weighted bins centred on the tabulated masses.
For each eps and mass bin i: xi_i, rho_i, M_nugget,i -> (M_G, BP-RP) by interpolation of the model grid
in log M (within a xi track), log xi and log rho_core (grid 0.01-100 rho_sun). Expected mirror stars in
bin i per unit f: s_i = w_i rho_DM/<M> V_eff,i. Bins are combined with the joint test of script 34
(contiguous groups in mass). Reference: all mirror stars 1 M_sun with rho_core = rho_sun, T_core = 1.5e7 K
(script 17 convention), same age.

Output: data/mass_function_limits.csv, figures/mass_function_limits.png
"""
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

J = __import__("34_population_joint")
lim = __import__("17_epsilon_limit")

RHO_SUN = 160.0
# Chabrier & Baraffe 1997 Table 2 ([M/H]=0): mass -> {age: (log Tc, log rho_c)}
CB97 = {
    0.10: {1: (6.658, 2.607), 10: (6.659, 2.607)},
    0.15: {1: (6.759, 2.349), 10: (6.760, 2.346)},
    0.20: {1: (6.813, 2.196), 10: (6.810, 2.177)},
    0.30: {1: (6.879, 1.996), 10: (6.863, 1.935)},
    0.40: {1: (6.905, 1.852), 10: (6.897, 1.859)},
    0.50: {1: (6.935, 1.848), 10: (6.930, 1.880)},
    0.60: {1: (6.969, 1.860), 10: (6.976, 1.921)},
    0.70: {1: (7.009, 1.876), 10: (7.031, 1.992)},
    0.80: {1: (7.051, 1.897), 10: (7.097, 2.111)},
    1.00: {1: (np.log10(1.57e7), np.log10(150.0)), 10: (np.log10(1.57e7), np.log10(150.0))},
}
RHOS = [0.01, 0.1, 1.0, 10.0, 100.0]
AGES = [1, 10]


def chabrier_bins():
    m = np.array(sorted(CB97))
    edges = np.concatenate([[0.1], np.sqrt(m[:-1] * m[1:]), [1.0]])
    lg = np.linspace(-1, 0, 2001)
    pdf = np.exp(-(lg - np.log10(0.079)) ** 2 / (2 * 0.69**2))  # dN/dlog m
    w = np.array([pdf[(lg >= np.log10(a)) & (lg < np.log10(b))].sum() for a, b in zip(edges[:-1], edges[1:])])
    w /= w.sum()
    return m, w, float(np.sum(w * m))


_grid = {}


def grid(rho):
    if rho not in _grid:
        m = lim.models({0.01: "0.01", 0.1: "0.1", 1.0: "1", 10.0: "10", 100.0: "100"}[rho])
        tr = {}
        for xi in np.arange(np.floor(m.Xi.min() * 2) / 2, m.Xi.max() + 0.01, 0.5):
            b = m[np.abs(m.Xi - xi) < 0.26].sort_values("Mass")
            if len(b) >= 2:
                tr[round(xi, 2)] = (b.Mass.values, b.G.values, b["Gbp-Grp"].values)
        _grid[rho] = tr
    return _grid[rho]


def at_rho(rho, logxi, logM):
    """(M_G, BP-RP) on one rho grid, linear in log xi between 0.5-dex tracks; None if outside."""
    tr = grid(rho)
    xs = np.array(sorted(tr))
    if not (xs.min() <= logxi <= xs.max()):
        return None
    lo = xs[xs <= logxi + 1e-9].max()
    hi = xs[xs >= logxi - 1e-9].min()
    out = []
    for x in {lo, hi}:
        lm, mg, br = tr[x]
        if not (lm.min() <= logM <= lm.max()):
            return None
        out.append((x, np.interp(logM, lm, mg), np.interp(logM, lm, br)))
    if len(out) == 1:
        return out[0][1:]
    (x0, g0, b0), (x1, g1, b1) = sorted(out)
    t = (logxi - x0) / (x1 - x0)
    return g0 + t * (g1 - g0), b0 + t * (b1 - b0)


def model_point(rho, logxi, logM):
    """Interpolate in log rho between neighbouring grid densities."""
    lr = np.log10(rho)
    lgs = np.log10(RHOS)
    if not (lgs.min() <= lr <= lgs.max()):
        return None
    i = np.clip(np.searchsorted(lgs, lr) - 1, 0, len(lgs) - 2)
    a, b = at_rho(RHOS[i], logxi, logM), at_rho(RHOS[i + 1], logxi, logM)
    if a is None or b is None:
        return None
    t = (lr - lgs[i]) / (lgs[i + 1] - lgs[i])
    return a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])


def setup(points, weights, mbar):
    """points: list of (M_G, BP-RP) or None per bin. Returns the joint-test dict of script 34."""
    pts, s = [], []
    for p, w in zip(points, weights):
        if p is None:
            continue
        pts.append(p)
        s.append(w * counts.RHO_DM / mbar * counts.volume(p[0], p[1], complete=True))
    if not pts:
        return None
    k = len(pts)
    groups = [(a, b) for a in range(k) for b in range(a, k)]
    masks = [J.in_boxes([p]) for p in pts]
    N = []
    for a, b in groups:
        mf = np.logical_or.reduce([masks[i][0] for i in range(a, b + 1)])
        mb = np.logical_or.reduce([masks[i][1] for i in range(a, b + 1)])
        N.append(int(mf.sum() + counts.HN[mb].sum()))
    return dict(s=np.array(s), groups=groups, N=np.array(N))


def main():
    m, w, mbar = chabrier_bins()
    print("IMF bins:", ", ".join(f"{a:.2f}:{b:.3f}" for a, b in zip(m, w)), f"<M> = {mbar:.3f} M_sun")
    for a in AGES:
        rc = [10 ** CB97[x][a][1] / RHO_SUN for x in m]
        tc = [10 ** CB97[x][a][0] for x in m]
        print(f"age {a} Gyr: rho_core/rho_sun {min(rc):.2f}-{max(rc):.2f}, T_core {min(tc):.2e}-{max(tc):.2e} K")
    rows = []
    for age in AGES:
        for eps in np.logspace(-11.5, -7.5, 33):
            # mass function
            pts = []
            for x in m:
                ltc, lrc = CB97[x][age]
                rho = 10**lrc / RHO_SUN
                logxi = np.log10(0.45 * eps**2 * (1.5e7 / 10**ltc) ** 0.5)
                logM = np.log10(1e16 / rho * age)
                pts.append(model_point(rho, logxi, logM))
            d = setup(pts, w, mbar)
            f_imf = J.f_limit(d)[0] if d is not None else np.inf
            # reference: 1 M_sun, rho_core = rho_sun, T_core = 1.5e7 K
            p0 = model_point(1.0, np.log10(0.45 * eps**2), np.log10(1e16 * age))
            f_ref = counts.f_max(*p0)[0] if p0 is not None else np.inf
            # mass function, but number density only (all stars Sun-like cores): isolates the 1/<M> effect
            f_num = f_ref * mbar
            rows.append(dict(age=age, eps=eps, f_imf=f_imf, f_ref=f_ref, f_num_only=f_num,
                             n_bins=0 if d is None else len(d["s"]),
                             s_frac_visible=0 if d is None else float(np.sum(d["s"]) / (counts.RHO_DM / mbar))))
        print(f"age {age} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv("data/mass_function_limits.csv", index=False)
    return R


def summary(R):
    for age, g in R.groupby("age"):
        for c in ["f_ref", "f_num_only", "f_imf"]:
            x = g[np.isfinite(g[c])]
            c1, c2 = x[x[c] < 1], x[x[c] < 0.01]
            s = f"f<1 eps {c1.eps.min():.1e}-{c1.eps.max():.1e}" if len(c1) else "f<1 nowhere"
            s += f"; f<1% eps {c2.eps.min():.1e}-{c2.eps.max():.1e}" if len(c2) else "; f<1% nowhere"
            print(f"age {age:2d} {c:11s}: {s}; best {x[c].min():.1e}")
        both = g[np.isfinite(g.f_imf) & np.isfinite(g.f_ref)]
        r = both.f_imf / both.f_ref
        print(f"   f_imf/f_ref median {r.median():.2f}, range {r.min():.2f}-{r.max():.2f} (n={len(r)})")


def plot(R):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, (age, g) in zip(axes, R.groupby("age")):
        ax.plot(g.eps, g.f_ref, "k-o", ms=3, label="all 1 M☉, ρ_core = ρ☉ (reference)")
        ax.plot(g.eps, g.f_num_only, "k:", label="reference × <M> (number density only)")
        ax.plot(g.eps, g.f_imf, "-o", color="tab:red", ms=3, label="Chabrier IMF 0.1–1 M☉, CB97 cores")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axhline(1, color="grey", ls=":")
        ax.set_ylim(1e-5, 1e3)
        ax.set_xlabel("ε")
        ax.set_title(f"age {age} Gyr")
    axes[0].set_ylabel("95% upper limit on f")
    axes[0].legend(fontsize=8)
    plt.suptitle("Optically thin nuggets: mirror-star mass function vs Sun-like mirror stars")
    plt.tight_layout()
    plt.savefig("figures/mass_function_limits.png", dpi=120)
    print("saved figures/mass_function_limits.png")


if __name__ == "__main__":
    R = main()
    summary(R)
    plot(R)
