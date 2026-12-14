"""Bondi-nugget hypothesis, part 4b: what limits the nugget luminosity when the demanded heating L_heat = alpha M is
large ("saturation"), and how the Gaia limits change.

The published models take the mirror star as an unperturbed heat bath. Three things bound the real luminosity:
 (1) thermal: heat flows only while the nugget is colder than the mirror core (checked with the direct structure
     models of script 43: nugget central temperature vs T_core = 1.5e7 K);
 (2) supply: the heat is taken out of the mirror plasma inside the nugget. If the demand exceeds what can flow in, that
     plasma cools to the nugget temperature and the luminosity is whatever the hot surroundings conduct inwards,
         L_cond = (4 pi / 5) R_sink K T_core,   K = 4 a c T_core^3 / (3 kappa rho_core)
     (steady diffusion into a sink sphere, K ~ T^4 at constant pressure gives the 1/5; R_sink = R_photo / 3).
     kappa = 0.34 + 0.86 (rho_core/rho_sun) cm^2/g: electron scattering + Kramers normalised to 1.2 cm^2/g at the solar
     centre. This is a floor: a non-degenerate core answers a central sink by contracting and burning faster (the
     usual stellar thermostat), which only adds supply;
 (3) budget: the nuclear reservoir of a 1 M_sun star, E_nuc = 0.1 * 0.007 M c^2; a nugget at L_nug shortens the
     main-sequence life by 1/(1 + L_nug/L_sun).
Brackets for the limits: "thermostat" L = min(L_heat, L_sun) (as in scripts 41-42),
"conduction" L = min(L_heat, L_sun, L_cond(R(L))) with radiative K only, and
"conduction+e" the same with K = K_rad + K_e: electron conduction matters once the mirror core is degenerate
(T_core/T_F = 0.5 at rho_core = 10, 0.1 at rho_core = 100). K_e: degenerate electrons scattering on ions
(Yakovlev & Urpin 1980; Wiedemann-Franz, nu_ei = 4 e^4 m* Lambda <Z^2>/<Z> / (3 pi hbar^3), Lambda from their liquid/gas
formula, floor 1) and the non-degenerate Spitzer-Braginskii value; the larger of the two is taken (they cross at
T/T_F ~ 0.9 within a factor 1). Mirror-core composition X = 0.35, Y = 0.65 (solar centre today); X = 0 as a check.
Nugget masses: script 42 (BHL with Park&Ricotti-like feedback), disk u = 30 km/s and halo u = 250 km/s, 10 Gyr.
T_eff and R from the emulator (script 41), corrected by the direct models of script 43 where those exist.
Outputs: data/saturation.csv, figures/saturation.png
"""
import importlib
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
fb = importlib.import_module("42_hii_feedback")
A_RAD, CL, RSUN, LSUN, MH_KG, XH = 7.5657e-15, 2.998e10, 6.957e10, 3.828e33, 1.6735575e-27, 0.70
T_CORE, RHO_SUN, E_NUC = 1.5e7, 150.0, 0.1 * 0.007 * 1.989e33 * 2.998e10**2
SIG = 5.670374419e-5


HB, ME, KB, QE, MU = 1.0546e-27, 9.1094e-28, 1.3807e-16, 4.8032e-10, 1.6605e-24
X_CORE = 0.35


def K_cond(rho_f):
    """Radiative conductivity of the mirror core [erg/cm/s/K]."""
    kap = 0.34 + 0.86 * rho_f
    return 4 * A_RAD * CL * T_CORE**3 / (3 * kap * rho_f * RHO_SUN)


def _plasma(rho, X):
    Y = 1 - X
    return rho * (X + Y / 2) / MU, rho * (X + Y) / MU, rho * (X + Y / 4) / MU     # n_e, sum n_j Z_j^2, n_ions


def degeneracy(rho_f, X=X_CORE, T=T_CORE):
    """T / T_F and the relativity parameter x = p_F / m_e c of the mirror-core electrons."""
    ne = _plasma(rho_f * RHO_SUN, X)[0]
    x = HB * (3 * np.pi**2 * ne) ** (1 / 3) / (ME * CL)
    return KB * T / (ME * CL**2 * (np.sqrt(1 + x * x) - 1)), x


def K_e(rho_f, X=X_CORE, T=T_CORE):
    """Electron thermal conductivity [erg/cm/s/K]: max(degenerate Yakovlev-Urpin, Spitzer-Braginskii)."""
    rho = rho_f * RHO_SUN
    ne, nz2, ni = _plasma(rho, X)
    th, x = degeneracy(rho_f, X, T)
    ms = ME * np.sqrt(1 + x * x)
    zb = nz2 / ne
    gam = zb**2 * QE**2 / ((3 / (4 * np.pi * ni)) ** (1 / 3) * KB * T)
    lam = max(1.0, np.log((2 * np.pi * zb / 3) ** (1 / 3) * np.sqrt(1.5 + 3 / gam)) - x * x / (2 * (1 + x * x)))
    k_deg = np.pi**2 * KB**2 * T * ne / (3 * ms * (4 * QE**4 * ms * lam / (3 * np.pi * HB**3) * nz2 / ne))
    lD = np.sqrt(KB * T / (4 * np.pi * QE**2 * (ne + nz2)))
    lnl = max(2.0, np.log(lD / max(QE**2 / (3 * KB * T), HB / np.sqrt(3 * ME * KB * T))))
    tau = 3 * np.sqrt(ME) * (KB * T) ** 1.5 / (4 * np.sqrt(2 * np.pi) * nz2 * QE**4 * lnl)
    return max(k_deg, 3.16 * ne * KB**2 * T * tau / ME)


def L_cond(R_cm, rho_f, sink=1 / 3, electrons=False, ke_scale=1.0, X=X_CORE):
    K = K_cond(rho_f) + (ke_scale * K_e(rho_f, X) if electrons else 0.0)
    return 4 * np.pi / 5 * sink * R_cm * K * T_CORE / LSUN


def TR(c, logM, L, rho, dcorr=None):
    """T_eff [K], R [cm] from the emulator, optionally shifted by the direct-model correction dlogT(rho, logM, logL)."""
    T = 10 ** (em.feats(logM, np.log10(L), np.log10(rho)) @ c)[0]
    if dcorr is not None:
        T *= 10 ** dcorr(rho, logM, np.log10(L))
    R = np.sqrt(L * LSUN / (4 * np.pi * SIG * T**4))
    return T, R


def L_floor(c, logM, Lh, rho, dcorr=None, sink=1 / 3, **kw):
    L = min(Lh, 1.0)
    for _ in range(60):
        T, R = TR(c, logM, L, rho, dcorr)
        Ln = min(Lh, 1.0, L_cond(R, rho, sink, **kw))
        if abs(np.log(Ln / L)) < 1e-4:
            break
        L = np.sqrt(L * Ln)
    return L


def correction():
    """Direct-model correction to the emulator temperature: nearest-node lookup of dlogT on the script-43 grid (hot
    models only); zero where no direct model exists."""
    try:
        D = pd.read_csv("data/heavy_nuggets.csv")
    except FileNotFoundError:
        return None
    D = D[(D["T"] > 5000) & np.isfinite(D.dlogT)]
    if not len(D):
        return None
    pts = np.c_[np.log10(D.rho_core), D.logM, D.logL]
    val = D.dlogT.values

    def f(rho, logM, logL):
        if logM < 21.5:
            return 0.0
        d = np.abs(pts - [np.log10(rho), logM, logL])
        if d[:, 0].min() > 0.01:
            return 0.0
        w = (d[:, 0] < 0.01)
        dd = (d[w, 1] / 1.0) ** 2 + (d[w, 2] / 1.0) ** 2
        return float(val[w][np.argmin(dd)]) if dd.min() < 2.0 else 0.0
    return f


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    dcorr = correction()
    print("direct-model correction:", "on" if dcorr else "off")
    print("conduction: rho_core, kappa, K [erg/cm/s/K], L_cond/Lsun at R_photo = 0.01, 0.03, 0.1, 0.3 Rsun (R_sink = R/3):")
    for r in [0.01, 0.1, 1.0, 10.0, 100.0]:
        print(f"  {r:6}  {0.34 + 0.86 * r:7.2f}  {K_cond(r):.2e}  " + " ".join(f"{L_cond(x * RSUN, r):.1e}" for x in (0.01, 0.03, 0.1, 0.3)))
    print("electron conduction: rho_core, T/T_F, x, K_e, K_e/K_rad (X = 0.35; X = 0), L_cond(rad+e)/Lsun at R = 0.01, 0.03 Rsun:")
    for r in [0.01, 0.1, 1.0, 10.0, 100.0]:
        th, x = degeneracy(r)
        print(f"  {r:6}  {th:6.2f}  {x:.2f}  {K_e(r):.2e}  {K_e(r) / K_cond(r):.2g}; {K_e(r, 0.0) / K_cond(r):.2g}   "
              + " ".join(f"{L_cond(y * RSUN, r, electrons=True):.1e}" for y in (0.01, 0.03)))
    rows = []
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for kin, kcode, duty in [("disk u=30", "u=30", 1.0), ("halo u=250", "u=250", 0.05)]:
            for eps in np.logspace(-14, -8, 25):
                logM = fb.grow(eps, rho, c, kcode, duty, "PR", taus=(10.0,))[0]
                Lh = 0.45 * eps**2 * rho * XH * (10**logM / 1e3) / MH_KG / (LSUN / 1e7)
                for br in ["thermostat", "conduction", "conduction+e", "conduction+e/3", "conduction+e He"]:
                    if br != "conduction+e" and br.startswith("conduction+e") and rho < 10:
                        continue      # sensitivity cases only where electrons matter
                    kw = {"conduction+e": dict(electrons=True), "conduction+e/3": dict(electrons=True, ke_scale=1 / 3),
                          "conduction+e He": dict(electrons=True, X=0.0)}.get(br, {})
                    L = min(Lh, 1.0) if br == "thermostat" else L_floor(c, logM, Lh, rho, dcorr, **kw)
                    if L < 1e-11:
                        continue
                    T, R = TR(c, logM, L, rho, dcorr)
                    MG, BR = em._bb(T, R / 100)
                    f, n = counts.f_max(MG, BR)
                    rows.append(dict(rho_core=rho, kin=kin, eps=eps, bracket=br, logM=logM, L_heat=Lh, L=L, T=T,
                                     R_Rsun=R / RSUN, MG=MG, BR=BR, f_max=f, n_obs=n,
                                     life_factor=1 / (1 + L), drained=L * LSUN * 1e10 * 3.156e7 / E_NUC))
        print(f"rho_core {rho} done", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv("data/saturation.csv", index=False)
    return S


def summary(S):
    pd.set_option("display.width", 250)
    for br in ["conduction", "conduction+e"]:
        _lum(S, br)
    print("\nsensitivity at eps = 1e-10, disk (L/Lsun, M_G, f_max):")
    g = S[(S.kin == "disk u=30") & np.isclose(np.log10(S.eps), -10, atol=0.01) & (S.rho_core >= 10)]
    print(g[["rho_core", "bracket", "L", "T", "MG", "BR", "f_max"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    _limits(S)


def _lum(S, br):
    print(f"\nluminosity in the {br} bracket, L/Lsun (disk, 10 Gyr); demand L_heat in brackets:")
    g = S[(S.kin == "disk u=30") & (S.bracket == br)]
    for eps in [1e-13, 1e-12, 1e-11, 1e-10, 1e-9]:
        r = g[np.isclose(np.log10(g.eps), np.log10(eps), atol=0.01)]
        print(f"  eps {eps:.0e}: " + "  ".join(f"rho {a:g}: {b:.1e} ({c_:.0e}) T {t:.0f} K M_G {m:.1f}" for a, b, c_, t, m in
                                              zip(r.rho_core, r.L, r.L_heat, r["T"], r.MG)))


def _limits(S):
    for thr, lab in [(1.0, "f < 1"), (0.01, "f < 1%")]:
        print(f"\nsmallest eps with {lab} for all larger eps on the grid (10 Gyr); '-' = nowhere:")
        out = {}
        for (kin, br, rho), g in S.groupby(["kin", "bracket", "rho_core"]):
            g = g.sort_values("eps")
            ok = (g.f_max < thr).values
            i = len(ok)
            while i > 0 and ok[i - 1]:
                i -= 1
            out[(kin, br, rho)] = f"{g.eps.values[i]:.0e}" if i < len(ok) else "-"
        print(pd.Series(out).unstack().to_string())
    print("\nworst f_max at eps >= 1e-12 per (kin, bracket, rho_core):")
    print(S[S.eps >= 0.99e-12].groupby(["kin", "bracket", "rho_core"]).f_max.max().unstack().to_string(float_format=lambda x: f"{x:.1e}"))
    print("\nmain-sequence lifetime factor 1/(1 + L_nug/L_sun), disk: thermostat bracket min %.2f; conduction bracket min %.2f"
          % (S[(S.bracket == "thermostat") & (S.kin == "disk u=30")].life_factor.min(),
             S[(S.bracket == "conduction") & (S.kin == "disk u=30")].life_factor.min()))


def plot(S):
    fig, axes = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
    col = {"disk u=30": "tab:red", "halo u=250": "tab:purple"}
    st = {"thermostat": "-", "conduction": "--", "conduction+e": ":"}
    for ax, rho in zip(axes, [1.0, 10.0, 100.0]):
        for (kin, br), g in S[(S.rho_core == rho) & S.bracket.isin(list(st))].groupby(["kin", "bracket"]):
            g = g.sort_values("eps")
            ax.plot(g.eps, np.clip(g.f_max, 1e-6, 1e6), st[br], color=col[kin], label=f"{kin}, {br}")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.axhline(1, color="k", lw=0.7)
        ax.set_ylim(1e-5, 1e6); ax.set_xlabel("ε"); ax.set_title(f"ρ_core = {rho} ρ☉, 10 Gyr")
    axes[0].set_ylabel("95% upper limit on f"); axes[0].legend(fontsize=8)
    plt.suptitle("Saturation: L = min(L_heat, L☉) (solid); conduction floor, radiative (dashed) and radiative + electrons (dotted)")
    plt.tight_layout(); plt.savefig("figures/saturation.png", dpi=120)
    print("saved figures/saturation.png")


if __name__ == "__main__":
    S = main()
    summary(S)
    plot(S)
