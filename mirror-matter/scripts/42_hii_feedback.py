"""Bondi-nugget hypothesis, part 3: radiative (H II) feedback of the nugget on the accreting interstellar gas.

A hot nugget emits ionising photons, Q = 4 pi R^2 * (2 pi / c^2)(kT/h)^3 * int_{x0}^inf x^2/(e^x - 1) dx
(blackbody; real H-rich atmospheres have a Lyman edge, so this overestimates Q and the feedback).
The photo-ionised gas (T_in = 1e4 K, c_in = 11.7 km/s) resists accretion. Semi-analytic prescription in the spirit of
Park & Ricotti 2012-2013 (radiation-regulated accretion onto moving compact objects) and Keto 2003 (trapped H II regions):
  * trapped: Stromgren radius R_S < r_B,in = G M_MS / (2 c_in^2) -> gravity wins, plain BHL: rho_inf, (u^2 + c_inf^2)
  * R-type front, u >= 2 c_in: gas crosses the front, heated:      rho_inf, (u^2 + c_in^2)
  * D-type front, u <  2 c_in: pressure-confined ionised bubble:   rho_in = rho_inf (c_inf^2 + u^2)/(2 c_in^2), (u^2 + c_in^2)
  * "static" (pessimistic bound, every phase D-type and u ignored): rho_in = rho_inf c_inf^2/(2 c_in^2), c_in
Phases already ionised (WIM, HIM) are unaffected. Every feedback rate is capped at the no-feedback BHL rate;
"static" = min(PR, static formula). WNM: ballistic only (script 40).
Relative speeds: fixed u (as in scripts 40-41) or a 3-D Maxwellian with 1-D dispersion sigma (rate averaged over u).

The nugget luminosity grows with its mass, L = min(xi (rho_core/rho_sun) X M / m_H, L_cap), so dM/dt = F(M) and
t(M) = int dM / F(M) is computed exactly; M(tau) is read off at 1 and 10 Gyr. T_eff, R from the thick-nugget emulator
(script 41). Then the Gaia limit on f as before.
Outputs: data/hii_feedback.csv, figures/hii_feedback.png, data/hii_feedback.log
"""
import importlib
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.integrate import quad

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
b40 = importlib.import_module("40_bondi_nuggets")
G, MSUN, MH, KB, YR, HP, CL = 6.674e-8, 1.989e33, 1.6726e-24, 1.380649e-16, 3.156e7, 6.62607e-27, 2.99792458e10
LSUN_W, XH, ALPHA_B = 3.828e26, 0.70, 2.6e-13
T_IN = 1e4
C_IN = np.sqrt(KB * T_IN / (0.6 * MH))
R_BIN = G * MSUN / (2 * C_IN**2)
X0 = 13.6 * 1.602176634e-12
_I = {}


def photon_integral(x0):
    key = round(float(x0), 3)
    if key not in _I:
        _I[key] = quad(lambda x: x * x / np.expm1(x), x0, max(x0 + 60, 80))[0] if x0 < 700 else 0.0
    return _I[key]


def Q_ion(T, R_cm):
    x0 = X0 / (KB * T)
    return 4 * np.pi * R_cm**2 * 2 * np.pi / CL**2 * (KB * T / HP) ** 3 * photon_integral(x0)


def mdot_phase(n, T, mu, Q, u, mode):
    """Accretion rate [g/s] from one phase onto a 1 M_sun mirror star at relative speed u [cm/s] (array)."""
    rho = 1.4 * n * MH
    cinf = np.sqrt(KB * T / (mu * MH))
    k = 4 * np.pi * G**2 * MSUN**2
    bhl = k * rho / (u**2 + cinf**2) ** 1.5
    if mode == "none" or mu < 1:      # already ionised phases (WIM, HIM): no H II feedback
        return bhl
    R_S = (3 * Q / (4 * np.pi * n * n * ALPHA_B)) ** (1 / 3) if Q > 0 else 0.0
    if R_S < R_BIN:
        return bhl
    rtype = k * rho / (u**2 + C_IN**2) ** 1.5
    dtype = k * rho * (cinf**2 + u**2) / (2 * C_IN**2) / (u**2 + C_IN**2) ** 1.5
    pr = np.minimum(np.where(u >= 2 * C_IN, rtype, dtype), bhl)   # feedback only ever lowers the rate
    if mode == "static":
        return np.minimum(pr, k * rho * cinf**2 / (2 * C_IN**2) / C_IN**3)
    return pr


def speeds(kin):
    """(u grid [cm/s], weights) for the kinematic model."""
    if kin.startswith("u="):
        return np.array([float(kin[2:]) * 1e5]), np.array([1.0])
    s = float(kin.split("=")[1]) * 1e5
    u = np.linspace(0.05, 6, 300) * s
    w = u**2 * np.exp(-u**2 / (2 * s**2))
    return u, w / w.sum()


def mdot_total(M, eps, rho_core, c, kin, duty, mode, lcap=1.0):
    xi = 0.45 * eps**2
    L = min(xi * rho_core * XH * M / 1e3 / 1.6735575e-27 / LSUN_W, lcap)
    lm = max(np.log10(M), 15.0)
    if L > 1e-14:
        T = 10 ** (em.feats(lm, np.log10(L), np.log10(rho_core)) @ c)[0]
        R = np.sqrt(L * LSUN_W / (4 * np.pi * 5.670374419e-8 * T**4)) * 100
        Q = Q_ion(T, R)
    else:
        T, Q = 0.0, 0.0
    u, w = speeds(kin)
    tot = 0.0
    for ph, (n, Tg, ff, mu, fluid) in b40.PHASES.items():
        if fluid:
            tot += ff * np.sum(w * mdot_phase(n, Tg, mu, Q, u, mode))
        else:
            # ballistic (Cabral+2026) for the warm neutral medium, averaged over u
            tot += ff * np.sum(w * b40.mdot_ballistic(1.0, n, u / 1e5))
    return duty * tot, Q, T


def grow(eps, rho_core, c, kin, duty, mode, taus=(1.0, 10.0)):
    lM = np.linspace(10, 30, 401)
    F = np.array([mdot_total(10**x, eps, rho_core, c, kin, duty, mode)[0] for x in lM])
    M = 10**lM
    t = np.concatenate([[M[0] / F[0]], M[0] / F[0] + np.cumsum(np.diff(M) * 0.5 * (1 / F[1:] + 1 / F[:-1]))]) / YR
    return [float(np.interp(np.log10(tau * 1e9), np.log10(t), lM)) for tau in taus]


def f_for(logM, eps, rho, c, lcap=1.0):
    xi = 0.45 * eps**2
    L = min(xi * rho * XH * 10**logM / 1e3 / 1.6735575e-27 / LSUN_W, lcap)
    if L < 1e-11:
        return np.nan, np.nan, np.nan
    T, R, MG, BR = em.predict(c, logM, np.log10(L), rho)
    return counts.f_max(MG, BR)[0], MG, BR


KINS = [("disk u=30", "u=30", 1.0), ("disk sigma=15", "sigma=15", 1.0), ("disk sigma=25", "sigma=25", 1.0),
        ("halo u=250", "u=250", 0.05)]
MODES = ["none", "PR", "static"]


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    print(f"T_in = {T_IN:.0f} K, c_in = {C_IN / 1e5:.1f} km/s, 2 c_in = {2 * C_IN / 1e5:.1f} km/s, "
          f"r_B,in = {R_BIN:.2e} cm = {R_BIN / 1.496e13:.1f} AU")
    for n, T, ff, mu, fl in b40.PHASES.values():
        if fl and T < T_IN:
            print(f"  phase n={n}: trapping needs Q < {4 * np.pi / 3 * n * n * ALPHA_B * R_BIN**3:.1e} s^-1")
    rows = []
    eps_grid = np.logspace(-14, -8, 13)
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for name, kin, duty in KINS:
            for mode in MODES:
                for eps in eps_grid:
                    l1, l10 = grow(eps, rho, c, kin, duty, mode)
                    for tau, lm in [(1.0, l1), (10.0, l10)]:
                        f, MG, BR = f_for(lm, eps, rho, c)
                        rows.append(dict(rho_core=rho, kin=name, mode=mode, eps=eps, tau=tau, logM=lm, f_max=f, MG=MG, BR=BR))
        print(f"rho_core = {rho} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv("data/hii_feedback.csv", index=False)
    return R


def summary(R):
    pd.set_option("display.width", 250)
    print("\nnugget mass log10(M/g) at 10 Gyr, eps = 1e-11 (feedback depends on eps through L):")
    s = R[(R.tau == 10) & np.isclose(R.eps, 1e-11)].pivot_table(index=["kin", "mode"], columns="rho_core", values="logM")
    print(s.round(1).to_string())
    print("\nnugget mass at 10 Gyr, rho_core = 1, vs eps:")
    s = R[(R.tau == 10) & (R.rho_core == 1.0)].pivot_table(index=["kin", "mode"], columns="eps", values="logM")
    s.columns = [f"{x:.0e}" for x in s.columns]
    print(s.round(1).to_string())
    print("\nsmallest eps with f < 1 for all larger eps on the grid (10 Gyr); '-' = nowhere:")
    out = {}
    for (kin, mode, rho), g in R[R.tau == 10].groupby(["kin", "mode", "rho_core"]):
        g = g.sort_values("eps")
        ok = (g.f_max < 1).values
        idx = len(ok)
        while idx > 0 and ok[idx - 1]:
            idx -= 1
        out[(kin, mode, rho)] = f"{g.eps.values[idx]:.0e}" if idx < len(ok) else "-"
    T = pd.Series(out).unstack()
    print(T.to_string())
    print("\nsame for f < 1%:")
    out = {}
    for (kin, mode, rho), g in R[R.tau == 10].groupby(["kin", "mode", "rho_core"]):
        g = g.sort_values("eps")
        ok = (g.f_max < 0.01).values
        idx = len(ok)
        while idx > 0 and ok[idx - 1]:
            idx -= 1
        out[(kin, mode, rho)] = f"{g.eps.values[idx]:.0e}" if idx < len(ok) else "-"
    print(pd.Series(out).unstack().to_string())


def plot(R):
    fig, axes = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
    st = {"none": "-", "PR": "--", "static": ":"}
    col = {"disk u=30": "tab:red", "disk sigma=15": "tab:orange", "disk sigma=25": "tab:brown", "halo u=250": "tab:purple"}
    for ax, rho in zip(axes, [0.1, 1.0, 10.0]):
        for (kin, mode), g in R[(R.rho_core == rho) & (R.tau == 10)].groupby(["kin", "mode"]):
            g = g.sort_values("eps")
            ax.plot(g.eps, np.clip(g.f_max, 1e-6, 1e6), st[mode], color=col[kin], label=f"{kin}, {mode}")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.axhline(1, color="k", lw=0.7)
        ax.set_ylim(1e-5, 1e6); ax.set_xlabel("ε"); ax.set_title(f"ρ_core = {rho} ρ☉, 10 Gyr")
    axes[0].set_ylabel("95% upper limit on f"); axes[0].legend(fontsize=6.5, ncol=2)
    plt.suptitle("Bondi nuggets with H II feedback: none (solid), Park&Ricotti-like (dashed), static pessimistic (dotted)")
    plt.tight_layout(); plt.savefig("figures/hii_feedback.png", dpi=120)
    print("saved figures/hii_feedback.png")


if __name__ == "__main__":
    R = main()
    summary(R)
    plot(R)
