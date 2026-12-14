"""Limits on the dark-matter fraction f in mirror stars on the (nugget mass, eps) plane, for each mirror-star core
density, from Gaia DR4 (100 pc) with optically thin (Armstrong+2023, corrected tables) and optically thick
(Cabral+2026, blackbody-recomputed Gaia photometry, script 23) nugget models. Same conservative counting as script 17:
every DR4 quality source within |dBP-RP| < 0.2, |dM_G| < 0.5 inside the model's Gaia horizon is a possible mirror star.
The authors' own (bolometric) M_G for thick nuggets is kept for comparison."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import chi2
sys.path.insert(0, "scripts"); sel = __import__("02_select")
RHO_DM, G_LIM, M_MS, DBR, DMG = 0.0101, 20.0, 1.0, 0.2, 0.5
import counts  # faint individual sources + bright (M_G < 14) histogram
fmax = counts.f_max

rows = []
for rho in ["0.01", "0.1", "1", "10", "100"]:
    for f in ["PlottedNuggetProperties", "InterpolatedNuggets"]:
        p = pd.read_csv(f"data/models/thin/{rho}{f}.csv"); p.columns = [c.strip('#"') for c in p.columns]
        for _, r in p.dropna(subset=["G", "Gbp-Grp"]).iterrows():
            rows.append(dict(kind="thin", rho_core=float(rho), logxi=r.Xi, logM=r.Mass, MG=r.G, BR=r["Gbp-Grp"]))
th = pd.read_csv("data/models/thick/thick_photometry.csv")
for _, r in th.iterrows():
    rows.append(dict(kind="thick", rho_core=r.rho_core, logxi=np.log10(r.xi), logM=r.logM_g, MG=r.MG_bb, BR=r.BR_bb, T=r["T"]))
    rows.append(dict(kind="thick_authorsMG", rho_core=r.rho_core, logxi=np.log10(r.xi), logM=r.logM_g, MG=r.MG_auth, BR=r.BR_auth, T=r["T"]))
R = pd.DataFrame(rows)
res = [fmax(a, b) for a, b in zip(R.MG, R.BR)]
R["f_max"] = [x[0] for x in res]; R["n_obs"] = [x[1] for x in res]; R["eps"] = np.sqrt(10 ** R.logxi / 0.45)
R.to_csv("data/mass_eps_limits.csv", index=False)

print("fraction of model points with f_max < 1 / < 0.01:")
print(R.groupby(["kind", "rho_core"]).apply(lambda g: pd.Series(dict(n=len(g), f_lt_1=(g.f_max < 1).mean(), f_lt_1pc=(g.f_max < 0.01).mean())), include_groups=False).round(2).to_string())
tk = R[R.kind == "thick"].reset_index(drop=True); ta = R[R.kind == "thick_authorsMG"].reset_index(drop=True)
chg = ((ta.f_max < 1) & ~(tk.f_max < 1)).sum(); chg2 = (~(ta.f_max < 1) & (tk.f_max < 1)).sum()
print(f"\nthick: points 'excluded' (f<1) only with authors' bolometric M_G: {chg}; only with blackbody M_G: {chg2}")

rhos = [1e-5, 0.01, 0.1, 1, 10, 100, 1e5]
fig, axes = plt.subplots(2, 4, figsize=(20, 9), sharex=True, sharey=True); axes = axes.ravel()
for ax, rho in zip(axes, rhos):
    for kind, mk in [("thin", "o"), ("thick", "s")]:
        g = R[(R.kind == kind) & np.isclose(R.rho_core, rho)]
        if not len(g): continue
        sc = ax.scatter(g.logM, np.log10(g.eps), c=np.log10(np.clip(g.f_max, 1e-5, 1e3)), cmap="RdYlGn_r", vmin=-5, vmax=3, s=14, marker=mk, edgecolors="none")
    for tau, ls in [(1, "--"), (10, ":")]:
        ax.axvline(np.log10(1e16 / rho * tau), color="k", ls=ls, lw=0.8)
    ax.set_title(f"ρ_core = {rho:g} ρ☉   (○ thin, □ thick)", fontsize=10)
for ax in axes[4:]: ax.set_xlabel("log10 nugget mass [g]")
for ax in axes[::4]: ax.set_ylabel("log10 ε")
axes[-1].axis("off")
cb = fig.colorbar(sc, ax=axes.tolist(), shrink=0.8); cb.set_label("log10 f_max (95%); green = constrained")
fig.suptitle("Gaia DR4 100 pc: limit on mirror-star DM fraction vs nugget mass and ε  (dashed/dotted: geometric capture over 1/10 Gyr)")
plt.savefig("figures/mass_eps_limits.png", dpi=110, bbox_inches="tight"); print("saved figures/mass_eps_limits.png")
