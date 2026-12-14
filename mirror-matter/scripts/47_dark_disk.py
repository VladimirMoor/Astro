"""Bondi-nugget hypothesis, part 7: the kinematic loophole. How thick must the mirror-star population be to escape?

The earlier parts used two fixed cases: "disk" (u = 30 km/s, always inside the gas layer) and "halo" (u = 250 km/s,
5% of the time in the gas layer). Here the mirror stars form an isothermal population with vertical dispersion sigma_z,
sigma_R = 1.6 sigma_z, sigma_phi = 1.2 sigma_z (ratios of the Galactic thin/thick disk) and asymmetric drift
v_a = sigma_R^2 / 80 km/s (Stromberg relation, capped at 220 km/s).
 * vertical distribution: p(z) ~ exp(-Phi(z)/sigma_z^2) in the Kuijken & Gilmore (1989) local potential,
   K_z = 2 pi G [Sigma_0 z / sqrt(z^2 + D^2) + 2 rho_h z], Sigma_0 = 48 Msun/pc^2, D = 0.18 kpc, rho_h = 0.01 Msun/pc^3;
 * gas layers (midplane values of script 40 times a vertical profile): MC Gaussian 70 pc, CNM Gaussian 130 pc,
   WNM Gaussian 320 pc, WIM exponential 1 kpc, HIM exponential 3 kpc (Ferriere 2001, order of magnitude);
 * each phase's rate is weighted by w = int p(z) g(z) dz; relative speeds u to the (circular) gas are Monte-Carlo
   sampled; H II feedback as in script 42 ("PR"); growth over 10 Gyr solved exactly as in script 42;
 * luminosity in saturation: thermostat (L <= L_sun) and the conduction floor with electrons (script 44);
 * Gaia limit as before (counts.f_max). f is the LOCAL mirror-star mass density in units of the local DM density.
Runs single-threaded at low priority. Outputs: data/dark_disk.csv, data/dark_disk.log, figures/dark_disk.png
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
fb = importlib.import_module("42_hii_feedback")
sat = importlib.import_module("44_saturation")
b40 = importlib.import_module("40_bondi_nuggets")

GPC = 4.30091e-3          # G in pc (km/s)^2 / Msun
SIG0, DKG, RHOH = 48.0, 180.0, 0.01
LAYERS = {"MC": ("gauss", 70.0), "CNM": ("gauss", 130.0), "WNM": ("gauss", 320.0), "WIM": ("exp", 1000.0),
          "HIM": ("exp", 3000.0)}
SIGZ = [5, 10, 15, 20, 30, 45, 60, 80, 100, 130]
RHOS = [0.01, 0.1, 1.0, 10.0, 100.0]
EPS = np.logspace(-14, -8, 13)
rng = np.random.default_rng(1)


def phi(z):
    """Kuijken-Gilmore potential [(km/s)^2], z in pc."""
    return 2 * np.pi * GPC * (SIG0 * (np.sqrt(z**2 + DKG**2) - DKG) + RHOH * z**2)


def weights(sz):
    z = np.linspace(0, 30000, 30001)
    p = np.exp(-(phi(z) - phi(0)) / sz**2)
    p /= np.trapezoid(p, z)
    w = {}
    for ph, (kind, h) in LAYERS.items():
        g = np.exp(-0.5 * (z / h) ** 2) if kind == "gauss" else np.exp(-z / h)
        w[ph] = float(np.trapezoid(p * g, z))
    zmean = float(np.trapezoid(p * z, z))
    return w, zmean


def speed_hist(sz, n=40000, bins=120):
    sR, sp = 1.6 * sz, 1.2 * sz
    va = min(sR**2 / 80.0, 220.0)
    u = np.sqrt(rng.normal(0, sR, n) ** 2 + (rng.normal(0, sp, n) - va) ** 2 + rng.normal(0, sz, n) ** 2)
    h, e = np.histogram(u, bins=bins)
    c = 0.5 * (e[1:] + e[:-1])
    return c * 1e5, h / h.sum(), float(np.median(u))


def mdot(M, eps, rho_core, c, u, wu, wph):
    L = min(0.45 * eps**2 * rho_core * fb.XH * M / 1e3 / 1.6735575e-27 / fb.LSUN_W, 1.0)
    Q = 0.0
    if L > 1e-14:
        T = 10 ** (em.feats(max(np.log10(M), 15.0), np.log10(L), np.log10(rho_core)) @ c)[0]
        R = np.sqrt(L * fb.LSUN_W / (4 * np.pi * 5.670374419e-8 * T**4)) * 100
        Q = fb.Q_ion(T, R)
    tot = 0.0
    for ph, (n, Tg, ff, mu, fluid) in b40.PHASES.items():
        r = fb.mdot_phase(n, Tg, mu, Q, u, "PR") if fluid else b40.mdot_ballistic(1.0, n, u / 1e5)
        tot += wph[ph] * ff * np.sum(wu * r)
    return tot


def grow(eps, rho_core, c, u, wu, wph, tau=10.0):
    lM = np.linspace(10, 30, 201)
    F = np.array([mdot(10**x, eps, rho_core, c, u, wu, wph) for x in lM])
    M = 10**lM
    t = np.concatenate([[M[0] / F[0]], M[0] / F[0] + np.cumsum(np.diff(M) * 0.5 * (1 / F[1:] + 1 / F[:-1]))]) / fb.YR
    return float(np.interp(np.log10(tau * 1e9), np.log10(t), lM))


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    dcorr = sat.correction()
    rows = []
    print("sigma_z  <|z|>[pc]  median u[km/s]  weights MC CNM WNM WIM HIM")
    for sz in SIGZ:
        wph, zm = weights(sz)
        u, wu, umed = speed_hist(sz)
        print(f"{sz:6.0f} {zm:9.0f} {umed:12.0f}    " + " ".join(f"{wph[p]:.3f}" for p in LAYERS), flush=True)
        for rho in RHOS:
            for eps in EPS:
                logM = grow(eps, rho, c, u, wu, wph)
                Lh = 0.45 * eps**2 * rho * sat.XH * (10**logM / 1e3) / sat.MH_KG / (sat.LSUN / 1e7)
                for br in ["thermostat", "conduction+e"]:
                    L = min(Lh, 1.0) if br == "thermostat" else sat.L_floor(c, logM, Lh, rho, dcorr, electrons=True)
                    if L < 1e-11:
                        f, MG, BR = np.inf, np.nan, np.nan
                    else:
                        T, R = sat.TR(c, logM, L, rho, dcorr)
                        MG, BR = em._bb(T, R / 100)
                        f = counts.f_max(MG, BR)[0]
                    rows.append(dict(sigma_z=sz, z_mean=zm, u_med=umed, rho_core=rho, eps=eps, bracket=br, logM=logM,
                                     L=L, MG=MG, BR=BR, f_max=f))
    D = pd.DataFrame(rows)
    D.to_csv("data/dark_disk.csv", index=False)
    return D


def summary(D):
    pd.set_option("display.width", 250)
    for br in ["thermostat", "conduction+e"]:
        print(f"\n[{br}] log10 nugget mass at 10 Gyr (eps = 1e-10) and smallest eps with f < 1 for all larger eps:")
        out = {}
        for (sz, rho), g in D[D.bracket == br].groupby(["sigma_z", "rho_core"]):
            g = g.sort_values("eps")
            ok = (g.f_max < 1).values
            i = len(ok)
            while i > 0 and ok[i - 1]:
                i -= 1
            m = g[np.isclose(np.log10(g.eps), -10, atol=0.01)].logM.values[0]
            out[(sz, rho)] = f"{m:.1f} | " + (f"{g.eps.values[i]:.0e}" if i < len(ok) else "none")
        print(pd.Series(out).unstack().to_string())
        print(f"\n[{br}] f_max at eps = 1e-11 / 1e-10:")
        for e in (1e-11, 1e-10):
            g = D[(D.bracket == br) & np.isclose(np.log10(D.eps), np.log10(e), atol=0.01)]
            print(f"  eps {e:.0e}:")
            print(g.pivot(index="sigma_z", columns="rho_core", values="f_max").to_string(float_format=lambda x: f"{x:.1e}"))


def plot(D):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for ax, e in zip(axes, (1e-12, 1e-10)):
        for rho in RHOS:
            g = D[(D.bracket == "conduction+e") & (D.rho_core == rho) & np.isclose(np.log10(D.eps), np.log10(e), atol=0.01)]
            ax.plot(g.sigma_z, np.clip(g.f_max, 1e-6, 1e6), "o-", label=f"ρ_core = {rho:g} ρ☉")
        ax.set_yscale("log"); ax.axhline(1, color="k", lw=0.7); ax.set_xlabel("σ_z of mirror stars, km/s")
        ax.set_title(f"ε = {e:.0e}, 10 Gyr, conduction floor with electrons")
    axes[0].set_ylabel("95% upper limit on local f"); axes[0].legend(fontsize=8)
    plt.tight_layout(); plt.savefig("figures/dark_disk.png", dpi=120)
    print("saved figures/dark_disk.png")


if __name__ == "__main__":
    D = main()
    summary(D)
    plot(D)
