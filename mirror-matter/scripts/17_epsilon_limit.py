"""Upper limit on the fraction f of local dark matter in mirror stars, as a function of kinetic mixing eps,
from the Gaia DR4 100 pc colour-magnitude diagram and the optically thin nugget models of
Armstrong et al. (2023) (corrected Oct 2026 tables; photometry independently re-checked, script 16).

For a mirror-star core density rho_core and age tau, the captured nugget mass (geometric capture,
efficient for eps >~ 1e-12; Armstrong+2023 Eq. 7) is M ~ 1e16 g (rho_sun/rho_core)(tau/1 Gyr).
For each heating parameter xi on the model grid we interpolate the model's M_G and BP-RP to that mass.
eps ~ sqrt(xi / 0.45) (Eq. 5 with alpha_D = alpha, T_core = 1.5e7 K, m_H' = m_H, O(1) bracket = 1).

Conservative counting: every DR4 quality source inside |d(BP-RP)| < 0.2, |dM_G| < 0.5 of the model point
and within the model's Gaia horizon d_max counts as a possible mirror star. With N_obs such sources,
n < N_up(N_obs, 95%) / V(d_max) and f < n * M_MS / rho_DM.
"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import chi2
sys.path.insert(0, "scripts")
sel = __import__("importlib").import_module("02_select")

RHO_DM, G_LIM, M_MS = 0.0101, 20.0, 1.0  # M_sun/pc^3, mag, M_sun
DBR, DMG = 0.2, 0.5

def n_up(n): return 0.5 * chi2.ppf(0.95, 2 * (n + 1))

def models(rho):
    frames = []
    for f in ["PlottedNuggetProperties", "InterpolatedNuggets"]:
        p = pd.read_csv(f"data/models/thin/{rho}{f}.csv"); p.columns = [c.strip('#"') for c in p.columns]
        frames.append(p[["Xi", "Mass", "G", "Gbp-Grp", "Lumi"]])
    return pd.concat(frames).dropna()

def track(rho, logM_target):
    """M_G, BP-RP vs log xi at fixed nugget mass (interpolated within each 0.5-dex xi bin)."""
    m = models(rho); out = []
    for xi in np.arange(np.floor(m.Xi.min() * 2) / 2, m.Xi.max() + 0.01, 0.5):
        b = m[np.abs(m.Xi - xi) < 0.26].sort_values("Mass")
        if len(b) < 2 or not (b.Mass.min() <= logM_target <= b.Mass.max()):
            continue
        out.append((xi, np.interp(logM_target, b.Mass, b.G), np.interp(logM_target, b.Mass, b["Gbp-Grp"]),
                    np.interp(logM_target, b.Mass, b.Lumi)))
    return pd.DataFrame(out, columns=["logxi", "MG", "BR", "logL"])

if __name__ == "__main__":
    import counts  # faint individual sources + bright (M_G < 14) histogram
    res = []
    for rho in ["0.01", "0.1", "1", "10", "100"]:
        for tau in [0.1, 1.0, 10.0]:
            logM = np.log10(1e16 / float(rho) * tau)
            tr = track(rho, logM)
            for _, r in tr.iterrows():
                dmax = counts.dmax(r.MG)
                f, nobs = counts.f_max(r.MG, r.BR)
                res.append(dict(rho_core=float(rho), tau_Gyr=tau, logM=logM, logxi=r.logxi,
                                eps=np.sqrt(10**r.logxi / 0.45), MG=r.MG, BR=r.BR, logL=r.logL,
                                dmax_pc=dmax, n_obs=nobs, f_max=f))
    R = pd.DataFrame(res); R.to_csv("data/epsilon_limits.csv", index=False)
    pd.set_option("display.width", 220)
    for (rho, tau), g in R.groupby(["rho_core", "tau_Gyr"]):
        best = g.loc[g.f_max.idxmin()]
        c1, c2 = g[g.f_max < 1], g[g.f_max < 0.01]
        rng = (f"f<1 for eps {c1.eps.min():.1e}-{c1.eps.max():.1e}" if len(c1) else "f<1 nowhere")
        rng += (f"; f<1% for eps {c2.eps.min():.1e}-{c2.eps.max():.1e}" if len(c2) else "; f<1% nowhere")
        print(f"rho_core={rho:6.2f} tau={tau:5.1f} Gyr logM={g.logM.iloc[0]:.1f}: {rng}; "
              f"best f_max={best.f_max:.1e} at eps={best.eps:.1e} (M_G={best.MG:.1f}, BP-RP={best.BR:.2f}, N_obs={best.n_obs})")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), sharey=True)
    for ax, tau in zip(axes, [0.1, 1.0, 10.0]):
        for rho, col in zip([0.01, 0.1, 1, 10, 100], plt.cm.viridis(np.linspace(0, 0.9, 5))):
            g = R[(R.rho_core == rho) & (R.tau_Gyr == tau)].sort_values("eps")
            if len(g): ax.plot(g.eps, g.f_max, "o-", color=col, ms=3, label=f"ρ_core = {rho} ρ☉")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.axhline(1, color="k", ls=":")
        ax.set_xlabel("ε  (≈ √(ξ/0.45), α_D = α)"); ax.set_title(f"mirror-star age {tau} Gyr")
        ax.set_ylim(1e-5, 1e3)
    axes[0].set_ylabel("95% upper limit on f = ρ_MS / ρ_DM (M_MS = 1 M☉)"); axes[0].legend(fontsize=8)
    plt.suptitle("Gaia DR4 (100 pc) + optically thin nugget models (Armstrong+2023, corrected 2026)")
    plt.tight_layout(); plt.savefig("figures/epsilon_limits.png", dpi=120); print("saved figures/epsilon_limits.png")
