"""Hypothesis (ours): ordinary interstellar gas reaches mirror stars by Bondi-Hoyle-Lyttleton (BHL) accretion,
not only by direct (ballistic) hits on the nugget, so nuggets are much heavier than assumed so far.

Literature:
  Armstrong+2023 (arXiv:2311.18086, Eq. 7): geometric capture on the nugget, no focusing:
      M ~ 1e16 g (rho_sun/rho_core)(tau/1 Gyr)
  Cabral+2026 (arXiv:2604.00106, Sec. II): ballistic gravitational focusing onto the nugget,
      dN/dt = sqrt(3/2) n pi r_nug^2 v_esc^2/u  ->  M ~ 1e22 g per 1e8 yr (r_nug ~ 1e5 km, v_esc ~ 1500 km/s, u = 30 km/s)
Neither treats the gas as a fluid. A collisional (or magnetised) gas flowing past a mass M converges behind it on the
accretion line and is accreted from the BHL radius R_acc = 2 G M / (u^2 + c_s^2) ~ 2 AU, independent of the target
size. For an ordinary star wind and radiation pressure stop this; for ordinary gas a mirror star is bare gravity
(mirror photons, winds and magnetic fields couple only through eps). Accreted gas falls to the potential minimum,
where it collides with itself and the nugget and stays.

  Mdot_BHL = 4 pi lambda G^2 M^2 rho / (u^2 + c_s^2)^(3/2) * eta_acc
lambda = 1; eta_acc = 0.1-1 for turbulence/vorticity (Krumholz+2006) and other inefficiencies.
Only phases that behave as a fluid on the scale R_acc are counted (mean free path < R_acc):
ionised (WIM, HIM: Coulomb collisions and magnetic fields), cold neutral (CNM) and molecular clouds (MC).
Warm neutral medium (WNM, lambda_nn ~ 1e15 cm >> R_acc) is treated as collisionless -> ballistic only.
Local ISM phases (Ferriere 2001 order-of-magnitude): n_H [cm^-3], T [K], volume filling factor near the midplane.

Kinematics: "disk" (dark-disk or disk-like mirror stars, u = 30 km/s relative to the gas, always in the gas layer);
"halo" (u = 250 km/s, fraction of time inside the gas layer D = 0.05).

Then: limits on f from Gaia DR4 (counts.f_max with completeness) for nuggets of the predicted mass, using combined
thin (Armstrong+2023) and thick (Cabral+2026, blackbody photometry) model tracks at fixed xi.
Outputs: data/bondi_mass.csv, data/bondi_limits.csv, figures/bondi_limits.png
"""
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

G, MSUN, MH, KB, YR = 6.674e-8, 1.989e33, 1.6726e-24, 1.380649e-16, 3.156e7
PHASES = {  # name: (n_H, T, filling factor, mu, fluid?)
    "MC": (300.0, 15.0, 0.002, 2.3, True),
    "CNM": (30.0, 80.0, 0.01, 1.3, True),
    "WNM": (0.5, 8000.0, 0.35, 1.3, False),
    "WIM": (0.3, 8000.0, 0.20, 0.6, True),
    "HIM": (0.004, 1e6, 0.45, 0.6, True),
}
KIN = {"disk": (30.0, 1.0), "halo": (250.0, 0.05)}  # u [km/s], duty cycle in the gas layer


def mdot_bhl(m_ms, n, T, mu, u_kms):
    rho = 1.4 * n * MH  # incl. helium
    cs = np.sqrt(KB * T / (mu * MH))
    v = np.hypot(u_kms * 1e5, cs)
    return 4 * np.pi * G**2 * (m_ms * MSUN) ** 2 * rho / v**3


def mdot_ballistic(m_ms, n, u_kms, r_nug_km=1e5, vesc_kms=1500.0):
    """Cabral+2026 Sec. II: sqrt(3/2) n pi r^2 vesc^2 / u, in g/s (vesc ~ M^(1/2) at fixed rho_core, roughly)."""
    vesc = vesc_kms * 1e5 * np.sqrt(m_ms)
    return np.sqrt(1.5) * 1.4 * n * MH * np.pi * (r_nug_km * 1e5) ** 2 * vesc**2 / (u_kms * 1e5)


def accretion_table():
    rows = []
    for kin, (u, duty) in KIN.items():
        for m in [1.0, 0.3]:
            tot_b = tot_ball = 0.0
            for ph, (n, T, ff, mu, fluid) in PHASES.items():
                b = mdot_bhl(m, n, T, mu, u) * ff * duty if fluid else 0.0
                bl = mdot_ballistic(m, n, u) * ff * duty
                tot_b += b
                tot_ball += bl
                rows.append(dict(kin=kin, m_ms=m, phase=ph, mdot_bhl=b, mdot_ballistic=bl))
            rows.append(dict(kin=kin, m_ms=m, phase="TOTAL", mdot_bhl=tot_b, mdot_ballistic=tot_ball))
    A = pd.DataFrame(rows)
    A["M_per_Gyr_bhl"] = A.mdot_bhl * 1e9 * YR
    A["M_per_Gyr_ballistic"] = A.mdot_ballistic * 1e9 * YR
    A.to_csv("data/bondi_mass.csv", index=False)
    return A


def tracks(rho):
    """xi (0.5-dex) -> (logM, M_G, BP-RP) from thin + thick models, sorted by mass."""
    out = {}
    pts = []
    if rho in (0.01, 0.1, 1.0, 10.0, 100.0):
        key = {0.01: "0.01", 0.1: "0.1", 1.0: "1", 10.0: "10", 100.0: "100"}[rho]
        for f in ["PlottedNuggetProperties", "InterpolatedNuggets"]:
            p = pd.read_csv(f"data/models/thin/{key}{f}.csv")
            p.columns = [c.strip('#"') for c in p.columns]
            p = p.dropna(subset=["G", "Gbp-Grp"])
            pts += [(round(x * 2) / 2, m, g, b, "thin") for x, m, g, b in zip(p.Xi, p.Mass, p.G, p["Gbp-Grp"])]
    th = pd.read_csv("data/models/thick/thick_photometry.csv")
    th = th[np.isclose(th.rho_core, rho)]
    pts += [(round(np.log10(x) * 2) / 2, m, g, b, "thick") for x, m, g, b in zip(th.xi, th.logM_g, th.MG_bb, th.BR_bb)]
    P = pd.DataFrame(pts, columns=["xi", "logM", "MG", "BR", "kind"])
    for xi, g in P.groupby("xi"):
        g = g.sort_values("logM").drop_duplicates("logM")
        if len(g) >= 2:
            out[xi] = g
    return out


def f_at(track, logM):
    if not (track.logM.min() <= logM <= track.logM.max()):
        return np.nan, np.nan, np.nan, ""
    MG = np.interp(logM, track.logM, track.MG)
    BR = np.interp(logM, track.logM, track.BR)
    i = np.searchsorted(track.logM.values, logM)
    kind = track.kind.values[min(i, len(track) - 1)]
    return counts.f_max(MG, BR)[0], MG, BR, kind


def limits(A):
    rows = []
    scen = []
    for kin in KIN:
        mdot = A[(A.kin == kin) & (A.m_ms == 1.0) & (A.phase == "TOTAL")]
        b, bl = float(mdot.mdot_bhl.iloc[0]), float(mdot.mdot_ballistic.iloc[0])
        for tau in [1.0, 10.0]:
            for eta in [1.0, 0.1]:
                scen.append((f"{kin} BHL eta={eta}", kin, tau, np.log10((eta * b + bl) * tau * 1e9 * YR)))
            scen.append((f"{kin} ballistic (Cabral+2026)", kin, tau, np.log10(bl * tau * 1e9 * YR)))
    for rho in [0.1, 1.0, 10.0]:
        tr = tracks(rho)
        for tau in [1.0, 10.0]:
            scen_r = scen + [("geometric (Armstrong+2023)", "-", tau, np.log10(1e16 / rho * tau))]
            for name, kin, t, logM in scen_r:
                if t != tau:
                    continue
                for xi, track in tr.items():
                    f, MG, BR, kind = f_at(track, logM)
                    eps = np.sqrt(10**xi / 0.45)
                    # luminosity scaling L ~ xi (rho/rho_sun) N_H [W] (Armstrong+2023 Eq. 4)
                    L_sun = 10**xi * rho * 0.7 * 10**logM / MH / 3.828e26
                    rows.append(dict(rho_core=rho, tau=tau, scenario=name, logM=logM, logxi=xi, eps=eps,
                                     f_max=f, MG=MG, BR=BR, kind=kind, L_scaling_Lsun=L_sun))
    R = pd.DataFrame(rows)
    R.to_csv("data/bondi_limits.csv", index=False)
    return R


def summary(A, R):
    pd.set_option("display.width", 220)
    t = A[A.phase == "TOTAL"][["kin", "m_ms", "M_per_Gyr_bhl", "M_per_Gyr_ballistic"]]
    print("captured mass per Gyr [g] (eta_acc = 1):")
    print(t.to_string(index=False, float_format=lambda x: f"{x:.2e}"))
    print("per phase, disk, 1 M_sun:")
    print(A[(A.kin == "disk") & (A.m_ms == 1.0)][["phase", "M_per_Gyr_bhl", "M_per_Gyr_ballistic"]]
          .to_string(index=False, float_format=lambda x: f"{x:.2e}"))
    for (rho, tau, sc), g in R.groupby(["rho_core", "tau", "scenario"], sort=False):
        g = g[np.isfinite(g.f_max)]
        lm = R[(R.rho_core == rho) & (R.tau == tau) & (R.scenario == sc)].logM.iloc[0]
        if not len(g):
            print(f"rho={rho:5} tau={tau:4} {sc:32s} lgM={lm:5.1f}: no model at this mass")
            continue
        c1, c2 = g[g.f_max < 1], g[g.f_max < 0.01]
        s = f"f<1 eps {c1.eps.min():.1e}-{c1.eps.max():.1e}" if len(c1) else "f<1 nowhere"
        s += f"; f<1% eps {c2.eps.min():.1e}-{c2.eps.max():.1e}" if len(c2) else "; f<1% nowhere"
        print(f"rho={rho:5} tau={tau:4} {sc:32s} lgM={lm:5.1f}: {s}; best {g.f_max.min():.1e}; "
              f"models {len(g)} (eps {g.eps.min():.1e}-{g.eps.max():.1e})")


def plot(R):
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8), sharey=True)
    cols = {"geometric (Armstrong+2023)": "grey", "disk ballistic (Cabral+2026)": "tab:blue",
            "disk BHL eta=1.0": "tab:red", "disk BHL eta=0.1": "tab:orange",
            "halo ballistic (Cabral+2026)": "tab:cyan", "halo BHL eta=1.0": "tab:purple"}
    for ax, rho in zip(axes, [0.1, 1.0, 10.0]):
        for sc, c in cols.items():
            g = R[(R.rho_core == rho) & (R.tau == 10.0) & (R.scenario == sc) & np.isfinite(R.f_max)].sort_values("eps")
            if len(g):
                ax.plot(g.eps, np.clip(g.f_max, 1e-6, 1e4), "-o", ms=3, color=c,
                        label=f"{sc}, lgM={g.logM.iloc[0]:.1f}")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axhline(1, color="k", ls=":")
        ax.axvspan(1e-10, 1e-8, color="grey", alpha=0.1)
        ax.set_ylim(1e-6, 1e4)
        ax.set_xlabel("ε")
        ax.set_title(f"ρ_core = {rho} ρ☉, age 10 Gyr")
        ax.legend(fontsize=7)
    axes[0].set_ylabel("95% upper limit on f (Gaia DR4 100 pc)")
    plt.suptitle("Nugget mass from Bondi-Hoyle-Lyttleton accretion vs. earlier capture estimates (shaded: cosmological bounds region)")
    plt.tight_layout()
    plt.savefig("figures/bondi_limits.png", dpi=120)
    print("saved figures/bondi_limits.png")


if __name__ == "__main__":
    A = accretion_table()
    R = limits(A)
    summary(A, R)
    plot(R)
