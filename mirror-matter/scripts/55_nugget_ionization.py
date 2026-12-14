"""Bondi-nugget hypothesis, part 15: heating inside the nugget layer by layer, with its own ionisation.

Section 18n gave the heating channels for a NEUTRAL ordinary gas. The direct structure models of script 43
(data/heavy_nuggets.csv) show that heavy nuggets are hot inside (T_c ~ 1e5 - 2e6 K, rho_c up to ~200 g/cm^3), i.e.
mostly ionised. Here every direct model is re-integrated (its own central density and temperature), and the local
heating enhancement over the published rate is evaluated at each mass shell:
    K_loc = N + (1 - x) E_b + x [ E_b S_n + I(T_n) (N / N_noD) S_n ]
  N, E_b      - nuclear and mirror-electron channels with mirror-plasma screening (script 54, per rho_core);
  x           - hydrogen ionisation of the nugget gas (Saha, as in the opacity of nugget_structure);
  I(T_n)      - mirror nuclei -> free ordinary electrons (script 53, Spitzer form), screened like N;
  S_n         - Pauli blocking of the ordinary electrons when the nugget gas is degenerate (script 52 suppression
                applied to the nugget's own electron gas at rho_n, T_n), a rough factor for free targets.
K_eff = mass-weighted mean of K_loc. The structure is not re-solved with the new heating profile (the luminosity of a
thick nugget is fixed by its total heating; the profile matters only at second order) - a stated simplification.
Then thresholds: eps_eff = eps sqrt(K_eff(M, L)), solved at each (rho_core, kinematics) with M from script 44 and
L = L_heat(eps_eff), using data/electron_channels_feff.csv for f(eps_eff).
Outputs: data/nugget_ionization.csv, data/nugget_ionization_thresholds.csv, data/nugget_ionization.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.interpolate import LinearNDInterpolator  # noqa: E402

sys.path.insert(0, "scripts")
import nugget_structure as ns  # noqa: E402

s52 = importlib.import_module("52_degenerate_heating")
s53 = importlib.import_module("53_electron_channels")

LSUN_W = 3.828e26


def profile(xi, rho_ms_frac, rho_c, T_c):
    """Same equations as nugget_structure.integrate; returns mass shells (m, T, rho) up to the photosphere-ish edge."""
    rho_ms = rho_ms_frac * ns.RHO_SUN
    alpha = ns.X / ns.MH * rho_ms_frac * xi
    P_c = ns.KB / ns.MMM * rho_c * T_c + ns.A_RAD * T_c**4 / 3
    h = np.sqrt(3 * ns.KB * T_c / (ns.MMM * 4 * np.pi * ns.G * (rho_ms + rho_c)))
    r0 = 1e-4 * h

    def rhs(r, y):
        lnP, lnT, m = y
        P, T = np.exp(lnP), np.exp(lnT)
        rho = max(ns.rho_of(P, T), 1e-300)
        m_ms = 4 / 3 * np.pi * r**3 * rho_ms
        g = ns.G * (m_ms + m) / r**2
        beta = min(max(1 - ns.A_RAD * T**4 / (3 * P), 1e-8), 1.0)
        nr = 3 * ns.kappa(T, rho) * alpha * m * P / (16 * np.pi * ns.A_RAD * ns.C * ns.G * (m_ms + m) * T**4)
        nab = min(nr, ns.nabla_ad(beta))
        dlnP = -rho * g / P
        return [dlnP, nab * dlnP, 4 * np.pi * r**2 * rho]

    def vanish(r, y):
        return ns.rho_of(np.exp(y[0]), np.exp(y[1])) / rho_c - 1e-9
    vanish.terminal = True
    with np.errstate(all="ignore"):
        s = solve_ivp(rhs, [r0, 1e5 * h], [np.log(P_c), np.log(T_c), 4 / 3 * np.pi * r0**3 * rho_c],
                      events=[vanish], method="LSODA", rtol=1e-6, atol=1e-12, first_step=r0)
    P, T, m = np.exp(s.y[0]), np.exp(s.y[1]), s.y[2]
    rho = np.maximum(ns.rho_of(P, T), 1e-30)
    return m, T, rho


def x_ion(T, rho):
    with np.errstate(all="ignore"):
        KH = ns.SAHA * T**1.5 * np.exp(-13.59844 * ns.EV / (ns.KB * T)) / rho
    return np.sqrt(KH / (1 + KH))


_Scache = {}


def S_nugget(rho_si, T):
    """Pauli factor of the nugget's own electrons (cgs density in script 52)."""
    key = (round(np.log10(rho_si), 1), round(np.log10(T), 1))
    if key not in _Scache:
        rho_cgs = 10 ** key[0] / 1e3
        try:
            _Scache[key] = min(1.0, s52.suppression(rho_cgs, 10 ** key[1], mu_e=2 / (1 + ns.X))[0])
        except Exception:
            _Scache[key] = 1.0
    return _Scache[key]


def k_eff(row, B):
    b = B[B.rho_core == row.rho_core].iloc[0]
    xi = row.xi
    m, T, rho = profile(xi, row.rho_core, row.rho_c, row.Tc)
    if len(m) < 5:
        return np.nan, np.nan, np.nan
    dm = np.diff(m)
    Tm, rm = 0.5 * (T[1:] + T[:-1]), 0.5 * (rho[1:] + rho[:-1])
    x = x_ion(Tm, rm)
    Sn = np.array([S_nugget(r, t) for r, t in zip(rm, Tm)])
    Ifree = np.array([s53.i_channel(t) for t in Tm]) * b.N / b.N_noD
    K = b.N + (1 - x) * b.Eb_e + x * (b.Eb_e * Sn + Ifree * Sn)
    return float(np.sum(K * dm) / np.sum(dm)), float(np.sum(x * dm) / np.sum(dm)), float(np.sum(Sn * x * dm) / max(np.sum(x * dm), 1e-30))


def main():
    H = pd.read_csv("data/heavy_nuggets.csv").dropna(subset=["Tc", "rho_c"])
    B = pd.read_csv("data/born_channels.csv")
    rows = []
    for _, r in H.iterrows():
        K, xm, Sm = k_eff(r, B)
        rows.append(dict(rho_core=r.rho_core, logM=r.logM, logL=r.logL, Tc=r.Tc, rho_c_si=r.rho_c, T_eff=r["T"],
                         K_eff=K, x_mean=xm, S_nugget=Sm))
    D = pd.DataFrame(rows)
    D.to_csv("data/nugget_ionization.csv", index=False)
    pd.set_option("display.width", 200)
    print("mass-weighted heating enhancement K_eff over the published rate (rows logM, columns logL), per rho_core:")
    for rc, g in D.groupby("rho_core"):
        b = B[B.rho_core == rc].iloc[0]
        print(f"\nrho_core = {rc:g} (neutral-gas K of section 18n = {b.K_neutral:.1f}):")
        print(g.pivot_table(index="logM", columns="logL", values="K_eff").to_string(float_format=lambda v: f"{v:.1f}"))
        print("  mean ionisation by mass: " + ", ".join(f"logM {a:.0f}: {v:.2f}" for a, v in
                                                       g.groupby("logM").x_mean.mean().items()))
    # thresholds
    A = pd.read_csv("data/electron_channels_feff.csv")
    S44 = pd.read_csv("data/saturation.csv")
    out = []
    for (rho, kin), g in A.groupby(["rho_core", "kin"]):
        g = g.sort_values("eps")
        ok = (g.f_max < 1).values
        i = len(ok)
        while i > 0 and ok[i - 1]:
            i -= 1
        e_eff = g.eps.values[i] if i < len(ok) else np.nan
        logM = S44[(S44.rho_core == rho) & (S44.kin == kin)].sort_values("eps").logM.values[0]
        Lh = 0.45 * e_eff**2 * rho * 0.70 * (10**logM / 1e3) / 1.6735575e-27 / LSUN_W
        d = D[D.rho_core == rho].dropna(subset=["K_eff"])
        f = LinearNDInterpolator(np.c_[d.logM, d.logL], d.K_eff)
        lm = np.clip(logM, d.logM.min(), d.logM.max())
        ll = np.clip(np.log10(Lh), d.logL.min(), d.logL.max())
        K = float(f(lm, ll))
        b = B[B.rho_core == rho].iloc[0]
        out.append(dict(rho_core=rho, kin=kin, logM=logM, logL_at_threshold=np.log10(Lh), K_eff=K,
                        published=e_eff, neutral_18n=e_eff / np.sqrt(b.K_neutral), ionised=e_eff / np.sqrt(K)))
    O = pd.DataFrame(out)
    O.to_csv("data/nugget_ionization_thresholds.csv", index=False)
    print("\nthresholds (smallest eps with f < 1 for all larger eps), K_eff taken at the threshold model"
          " (logM, logL clipped to the direct-model grid 22-28, -4-0):")
    print(O.to_string(index=False, float_format=lambda v: f"{v:.2g}"))


if __name__ == "__main__":
    main()
