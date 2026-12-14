"""Figures for PREPRINT_DRAFT.md.

Fig. 1 (figures/preprint_limits.png): 95% upper limit on f versus eps for disk and halo kinematics, five mirror-core
  densities. Dashed: published heating rate; solid: Born-approximation heating with ionisation, structure re-solved
  (sections 18n-18ts): f_final(eps) = f_published(eps sqrt(K)), K = (eps_thr,published / eps_thr,final)^2 from
  data/layered_heating.csv and data/dim_nuggets_thresholds.csv.
Fig. 2 (figures/preprint_heat_sink.png): 1 Msun mirror star with a central heat sink (section 18u): central mirror
  temperature and the nugget strength A needed for a given sink, for three nugget radii.
Colour: rho_core and r_n are ordered quantities, so one blue ramp, light -> dark (reference palette steps 300-700);
rho_core in a legend (five ordered steps), r_n labelled directly.
"""
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
RAMP5 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]
RAMP3 = ["#6aabf1", "#2370cd", "#0e3d7e"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})


def fig_limits():
    F = pd.read_csv("data/electron_channels_feff.csv")
    T = pd.read_csv("data/layered_heating.csv")
    P = pd.read_csv("data/dim_nuggets_thresholds.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
    for ax, kin, title in zip(axs, ["disk u=30", "halo u=250"], ["disk kinematics (u = 30 km/s)", "halo kinematics (u = 250 km/s)"]):
        for c, rc in zip(RAMP5, [0.01, 0.1, 1.0, 10.0, 100.0]):
            g = F[(F.rho_core == rc) & (F.kin == kin)].sort_values("eps")
            le, lf = np.log10(g.eps.values), np.log10(np.clip(g.f_max.values, 1e-6, 1e6))
            pub = P[(P.rho_core == rc) & (P.kin == kin)].published.values[0]
            fin = T[(T.rho_core == rc) & (T.kin == kin)].threshold_layered.values[0]
            K = (pub / fin) ** 2
            ax.plot(10**le, 10**lf, color=c, lw=1.2, ls=(0, (3, 2)), alpha=0.9)
            le2 = le - 0.5 * np.log10(K)
            ax.plot(10**le2, 10**lf, color=c, lw=2, label=f"{rc:g}")
        ax.axhline(1, color=INK2, lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(3e-17, 1e-8)
        ax.set_ylim(1e-5, 1e3)
        ax.set_title(title, color=INK, fontsize=9.5, loc="left")
        ax.set_xlabel("kinetic mixing ε")
    axs[0].set_ylabel("95% upper limit on f")
    from matplotlib.lines import Line2D
    axs[0].legend(handles=[Line2D([], [], color=INK2, lw=1.2, ls=(0, (3, 2)), label="published heating"),
                           Line2D([], [], color=INK2, lw=2, label="Born heating, ionised nugget")], loc="upper right", fontsize=8)
    axs[1].text(2e-11, 1.4, "f = 1", color=INK2, fontsize=8)
    axs[1].legend(loc="lower left", fontsize=8, title="ρ_core / ρ☉", title_fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/preprint_limits.png", dpi=180)
    print("figures/preprint_limits.png")


def fig_heat_sink():
    D = pd.read_csv("data/heat_sink_star.csv")
    base = D[D.L_sink == 0].iloc[0]
    D = D[D.ok & (D.L_sink > 0)]
    L0 = base.L_surf
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for c, rn in zip(RAMP3, [0.01, 0.03, 0.1]):
        g = D[np.isclose(D.r_n, rn)].sort_values("L_sink")
        x = g.L_sink / L0
        axs[0].plot(x, g.Tc, color=c, lw=2, marker="o", ms=3.5)
        A = g.L_sink * np.sqrt(g.Tc) / g.rho_c
        axs[1].plot(x, A / A.iloc[0], color=c, lw=2, marker="o", ms=3.5)
        axs[0].annotate(f"r_n = {rn} R☉", (x.iloc[-1], g.Tc.iloc[-1]), xytext=(4, 0), textcoords="offset points",
                        color=INK, fontsize=7.5, va="center")
        axs[1].annotate(f"r_n = {rn} R☉", (x.iloc[-1], (A / A.iloc[0]).iloc[-1]), xytext=(4, 0),
                        textcoords="offset points", color=INK, fontsize=7.5, va="center")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("heat sink L_sink / L₀ (L₀ = 0.74 L☉)")
        ax.set_xlim(8e-4, 12)
    axs[0].set_ylabel("central mirror temperature, K")
    axs[0].set_title("cold pocket around small nuggets", color=INK, fontsize=9.5, loc="left")
    axs[1].set_ylabel("nugget strength A needed (relative)")
    axs[1].set_title("heating law A ρ T^(-1/2): fold = no steady state", color=INK, fontsize=9.5, loc="left")
    fig.tight_layout()
    fig.savefig("figures/preprint_heat_sink.png", dpi=180)
    print("figures/preprint_heat_sink.png")


if __name__ == "__main__":
    fig_limits()
    fig_heat_sink()
