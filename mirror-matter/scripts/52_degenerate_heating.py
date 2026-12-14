"""Bondi-nugget hypothesis, part 12: heating of ordinary matter by a DEGENERATE mirror plasma (fixes section 18k).

Version 2 (after reading Armstrong+2023, arXiv:2311.18086, data/papers/armstrong2023): the published rate (their
Eq. 1, 5, 6) is the NUCLEUS-NUCLEUS channel: an ordinary nucleus (screened at the Bohr radius a0) hit by mirror nuclei,
Gamma = n' (2 pi eps^2 alpha alpha' Z^2 Z'^2 / m) (1/v_rel) L, L = log(8 a0^2 mu^2 v^2 / hbar^2 - 1) ~ 14, and
xi = 0.45 eps^2 (1.5e7/T)^(1/2) sum_i,i' q_i eta'_i' Z_i^2 Z'_i'^2 / sqrt(A_i A'_i') L_ii'/L_HH'. Mirror electrons are
not in it, so the electron degeneracy below does not touch it. For a mirror white dwarf the composition factor is
C/O instead of hydrogen and the screening length is the mirror ion-sphere radius instead of a0; variants:
  "Armstrong, a_ion"   - their Eq. 5/6 with b_max = ion-sphere radius of the mirror C/O liquid (baseline);
  "Armstrong, a0"      - their prescription unchanged (b_max = a0), an upper case;
  "classical, L = 1"   - Coulomb logarithm floor 1 (strongly coupled, classical regime Z Z' e^2/(hbar v) >> 1), a lower case.
Points 1-3 below (Spitzer calibration, degenerate electron factor S, Spitzer ion channel) are kept as the cross-check
of version 1: lnL = 0.19 in point 1 means the published rate is NOT the e-e channel; with p-p Spitzer the same
calibration needs lnL ~ 8, close to the paper's L ~ 14.

The heating rate used so far, xi = 0.45 eps^2 W per ordinary H atom at the solar centre with xi ~ n'/sqrt(T')
(Armstrong+2023; Cabral+2026 physics.L_heating), is classical (Spitzer) energy exchange of ordinary particles with
a Maxwellian mirror plasma. In a mirror white dwarf (rho' = 3.5e6 g/cm^3) the mirror electrons are degenerate and
relativistic (T_F ~ 3e9 K >> T' ~ 1e7 K) and the mirror C/O ions are a strongly coupled liquid (Gamma ~ 50).

1. Calibration: Spitzer energy transfer from a Maxwellian mirror electron bath to a cold ordinary electron,
   P = (3/2) k T' / t_eq, t_eq = 3 m_e^2 (kT'/m_e)^(3/2) / (8 sqrt(2 pi) n' eps^2 e^4 lnL); the value of lnL that
   reproduces xi = 0.45 eps^2 W at the solar centre is printed (it should be a few).
2. Degenerate electron bath: for a target slow compared with the bath electrons, heating P = 3 k T' gamma, gamma from
   the drag F = gamma M V = (2/(3(2 pi hbar)^3)) V int 4 pi p^2 dp (-df/de) p^2 v sigma_tr, sigma_tr = 4 pi e^4 lnL/(p^2 v^2).
   With -df/de = f(1-f)/kT the Pauli blocking is included. S(T', rho') = P_FD / P_MB at the same density and
   temperature (relativistic kinematics). For a light target (ordinary electron) the bath electron would have to
   give up ~E_F per large-angle collision, which is blocked, so S is an upper bound for electron targets.
3. Mirror-ion channel (classical ions, mirror C/O, Z = 6/8, A = 12/16 at 50/50): Spitzer transfer to a cold
   ordinary proton, relative to the calibrated electron channel at the same rho'. lnL = 1 (strong coupling: the
   closest-approach distance exceeds the ion-sphere radius); the mirror ions are a liquid or a crystal below
   ~3-5e6 K, where this is an order-of-magnitude estimate.
4. The resulting factor R(T') = q_true / q_used in script 50 is fed into the script-50 pipeline (mirror WD twins of
   the DR4 100 pc WDs) and the f limits are recomputed: "ions" (both channels, ion channel in absolute Spitzer units),
   "ions scaled" (ion channel x 0.19/4, as if the published rate's deficit against Spitzer e-e were a universal
   in-medium factor) and "electrons only" (S alone: the ion channel switched off, e.g. by the crystal / quantum
   regime below the ion Debye temperature ~7e6 K).
5. The same suppression for the dense main-sequence mirror cores of section 18d (rho_core = 10, 100 rho_sun).
Outputs: data/degenerate_heating.csv, data/degenerate_heating.log, figures/degenerate_heating.png
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import quad  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, "scripts")
w = importlib.import_module("50_mirror_wd_nuggets")

KB, ME, MP, MU, CL, HB, QE = 1.3807e-16, 9.1094e-28, 1.6726e-24, 1.6605e-24, 2.998e10, 1.0546e-27, 4.8032e-10
RHO_SUN_C, X_SUN = 150.0, 0.35     # solar-centre density and hydrogen fraction (as in the other scripts)
# The calibration gives lnL = 0.19 instead of the physical ~4 of the solar centre, i.e. the published xi is ~20 times
# below plain Spitzer e-e exchange. If that factor is a real in-medium suppression it applies to the ion channel too:
# variant "ions scaled" multiplies the ion channel by 0.19/4.
LNL_SUN_FRAC = 0.19 / 4.0


def n_e(rho, mu_e):
    return rho / (mu_e * MU)


# ---------------- 1. calibration of the classical rate ----------------
def p_spitzer(n2, Z2, m2, T2, m1, lnL):
    """Power [erg/s] to a cold test particle (charge 1, mass m1) from a Maxwellian bath, per eps^2."""
    teq = 3 * m1 * m2 * (KB * T2 / m2) ** 1.5 / (8 * np.sqrt(2 * np.pi) * n2 * Z2**2 * QE**4 * lnL)
    return 1.5 * KB * T2 / teq


def lnL_cal():
    ne = n_e(RHO_SUN_C, 2 / (1 + X_SUN))
    return 0.45e7 / p_spitzer(ne, 1, ME, 1.5e7, ME, 1.0)


# ---------------- 2. degenerate electron bath ----------------
def _eps(p):
    return np.sqrt((p * CL) ** 2 + (ME * CL**2) ** 2) - ME * CL**2


def _v(p):
    return p * CL**2 / (_eps(p) + ME * CL**2)


def _ndens(mu, T):
    """Electron density for chemical potential mu (kinetic, erg) at T, Fermi-Dirac, spin 2."""
    kT = KB * T
    pmax = np.sqrt(((max(mu, 0) + 40 * kT + ME * CL**2) ** 2 - (ME * CL**2) ** 2)) / CL
    f = lambda p: p * p / (np.exp(np.clip((_eps(p) - mu) / kT, -700, 700)) + 1)
    pts = [np.sqrt(((mu + ME * CL**2) ** 2 - (ME * CL**2) ** 2)) / CL] if mu > 0 else None
    return 8 * np.pi / (2 * np.pi * HB) ** 3 * quad(f, 0, pmax, points=pts, limit=400)[0]


def suppression(rho, T, mu_e=2.0):
    """S = P(Fermi-Dirac) / P(Maxwell-Boltzmann) at the same n_e and T; also returns T/T_F."""
    ne = n_e(rho, mu_e)
    kT = KB * T
    lo, hi = -300 * kT, 1e3 * ME * CL**2
    mu = brentq(lambda m: np.log(_ndens(m, T) / ne), lo, hi, xtol=1e-6 * kT, maxiter=300)
    pmax = np.sqrt(((max(mu, 0) + 40 * kT + ME * CL**2) ** 2 - (ME * CL**2) ** 2)) / CL
    pts = [np.sqrt(((mu + ME * CL**2) ** 2 - (ME * CL**2) ** 2)) / CL] if mu > 0 else None

    def g(p):
        x = np.clip((_eps(p) - mu) / kT, -700, 700)
        f = 1 / (np.exp(x) + 1)
        return p * p * f * (1 - f) / _v(p)
    i_fd = quad(g, 0, pmax, points=pts, limit=400)[0]
    # Maxwell-Boltzmann at the same density (relativistic kinematics, normalised numerically)
    pm = np.sqrt(((60 * kT + ME * CL**2) ** 2 - (ME * CL**2) ** 2)) / CL
    norm = quad(lambda p: p * p * np.exp(-_eps(p) / kT), 0, pm, limit=400)[0]
    i_mb = quad(lambda p: p * p * np.exp(-_eps(p) / kT) / _v(p), 0, pm, limit=400)[0] / norm
    i_fd_n = i_fd / (ne * (2 * np.pi * HB) ** 3 / (8 * np.pi))
    pF = HB * (3 * np.pi**2 * ne) ** (1 / 3)
    TF = _eps(pF) / KB
    return i_fd_n / i_mb, T / TF


# ---------------- 3. mirror-ion channel ----------------
def ion_ratio(rho, T, lnL_ion=1.0):
    """Mirror C/O ions -> ordinary proton, relative to the classical electron channel at the same rho (calibrated)."""
    lc = lnL_cal()
    ne = n_e(rho, 2.0)
    p_el = p_spitzer(ne, 1, ME, T, ME, lc)
    p_ion = 0.0
    for Z, A, xm in ((6, 12, 0.5), (8, 16, 0.5)):
        n_i = rho * xm / (A * MU)
        p_ion += p_spitzer(n_i, Z, A * MU, T, MP, lnL_ion)
    return p_ion / p_el


A0, AMU = 5.2918e-9, 1.6605e-24


def L_arm(mu, m2, T, b):
    """Armstrong+2023 Eq. 6 with screening length b."""
    return np.log(max(8 * b * b * mu * mu * (3 * KB * T / m2) / HB**2 - 1, np.e))


def r_armstrong(T, rho, variant):
    """Ratio of the Armstrong rate for a hydrogen nugget in mirror C/O (50/50 by mass) to the rate used in script 50
    (bracket = 1, L = L_HH' at 1.5e7 K with a0); the sqrt(1.5e7/T) factor is already in script 50."""
    L_ref = L_arm(MP / 2, MP, 1.5e7, A0)
    n_i = sum(rho * x / (A * AMU) for A, x in ((12, 0.5), (16, 0.5)))
    a_ion = (3 / (4 * np.pi * n_i)) ** (1 / 3)
    tot = 0.0
    for Z, A, eta in ((6, 12, 0.5), (8, 16, 0.5)):
        mu = MP * A * MP / (MP + A * MP)
        if variant == "Armstrong, a_ion":
            L = L_arm(mu, A * MP, T, a_ion)
        elif variant == "Armstrong, a0":
            L = L_arm(mu, A * MP, T, A0)
        else:
            L = 1.0
        tot += eta * Z**2 / np.sqrt(A) * L / L_ref
    return tot


VARIANTS = ("Armstrong, a_ion", "Armstrong, a0", "classical, L = 1")


def main():
    lc = lnL_cal()
    print(f"1. calibration: Spitzer e-e transfer reproduces xi = 0.45 eps^2 W at the solar centre with lnL = {lc:.2f}")
    print("\n2./3. heating factor relative to the classical formula used in script 50, mirror WD core rho' = 3.5e6 g/cm^3:")
    print("   T'[K]     T'/T_F    S (electrons)   ions/electrons(classical)   R = S + ions")
    Tg = np.logspace(5.5, 8, 11)
    rows = []
    for T in Tg:
        S, tt = suppression(w.RHO_WD, T)
        ir = ion_ratio(w.RHO_WD, T)
        rows.append(dict(T=T, T_over_TF=tt, S=S, ion=ir, R=S + ir))
        print(f"   {T:.2e}  {tt:.2e}  {S:.2e}        {ir:.2e}                 {S + ir:.2e}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv("data/degenerate_heating.csv", index=False)
    print("\n   version 2 (Armstrong+2023 nucleus-nucleus rate, mirror C/O): ratio to the rate of script 50")
    for v in VARIANTS:
        print(f"   {v:18s}: " + "  ".join(f"{T:.0e}: {r_armstrong(T, w.RHO_WD, v):.2f}" for T in Tg[::2]))
        D["arm_" + v] = [r_armstrong(T, w.RHO_WD, v) for T in D["T"]]
    D.to_csv("data/degenerate_heating.csv", index=False)
    print(f"   check: L_HH' at the solar centre with a0 = {L_arm(MP / 2, MP, 1.5e7, A0):.1f} (paper: ~14); p-p Spitzer "
          f"reproduces xi with lnL = {lc * np.sqrt(MP / ME):.1f} (order-of-magnitude check)")
    print("\n5. dense main-sequence mirror cores (section 18d), T' = 1.5e7 K, X = 0.35 (mu_e = 1.48); mirror nuclei there are "
          "non-degenerate, so only an e-e channel (not part of the published rate) would be suppressed:")
    for rc in (0.01, 0.1, 1, 10, 100):
        S, tt = suppression(rc * RHO_SUN_C, 1.5e7, mu_e=2 / 1.35)
        print(f"   rho_core = {rc:6g} rho_sun: T'/T_F = {tt:.3g}, S = {S:.3g}  (e-e channel only; the published nucleus-nucleus rate is unaffected)")
    return D


def rerun(D):
    lT = np.log10(D["T"].values)
    fac = {v: (lambda Tc, y=np.log10(D["arm_" + v].values): 10 ** np.interp(np.log10(Tc), lT, y)) for v in VARIANTS}
    T = w.templates()
    Tgrid = np.logspace(3.5, 8, 19)
    ages = np.logspace(6, np.log10(1.3e10), 60)
    lims = []
    for m in (4e27, 4e23):
        Rtab = np.array([w.radius(m, t) for t in Tgrid])
        for mode in ("cold", "hot"):
            Rf = (lambda Tc: float(np.interp(np.log10(Tc), np.log10(Tgrid), Rtab))) if mode == "hot" else (lambda Tc: float(Rtab[0]))
            for var, qs in fac.items():
                for eps in np.logspace(-17, -10, 15):
                    Tc, Tn, R = w.evolve(eps, Rf, qs, ages, m)
                    a = np.clip(T.age_yr.values, ages[0], ages[-1])
                    tn = np.interp(np.log10(a), np.log10(ages), Tn)
                    rr = np.interp(np.log10(a), np.log10(ages), R)
                    mg, br = np.array([w.em._bb(x, y / 100) for x, y in zip(tn, rr)]).T
                    f, box, nb = w.limit(pd.DataFrame(dict(MG=mg, BR=br, dens=T.dens.values)), "")
                    lims.append(dict(m=m, radius=mode, variant=var, eps=eps, f_max=f, Tn_med=float(np.median(tn)),
                                     MG_med=float(np.average(mg, weights=T.dens)), box=str(box)))
                print(f"  m {m:.0e} {mode} {var} done", flush=True)
    L = pd.DataFrame(lims)
    L.to_csv("data/degenerate_heating_limits.csv", index=False)
    print("\n4. f limits (95%, best box, Bonferroni) for mirror-WD nuggets with the corrected heating:")
    P = L.pivot_table(index="eps", columns=["m", "variant", "radius"], values="f_max")
    pd.set_option("display.width", 250)
    print(P.to_string(float_format=lambda x: f"{x:.3g}"))
    return L


def plot(D, L):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    ax[0].loglog(D["T"], D.S, ":", label="degenerate e (v1 cross-check), S")
    for v in VARIANTS:
        ax[0].loglog(D["T"], D["arm_" + v], label=v)
    ax[0].set_xlabel("mirror WD core T′ [K]"); ax[0].set_ylabel("heating / classical formula"); ax[0].legend(fontsize=8)
    ax[0].set_title("ρ′ = 3.5·10⁶ g/cm³")
    old = pd.read_csv("data/mirror_wd.csv")
    for (m, var, mode), g in L.groupby(["m", "variant", "radius"]):
        ls = {"Armstrong, a_ion": "-", "Armstrong, a0": "--", "classical, L = 1": ":"}[var]
        col = "tab:blue" if m > 1e25 else "tab:red"
        ax[1].loglog(g.eps, g.f_max.clip(upper=1e3), ls, color=col, alpha=0.5 if mode == "hot" else 1,
                     label=f"{'disk' if m > 1e25 else 'halo'}, {var}, {mode}")
    for m, col in ((4e27, "tab:blue"), (4e23, "tab:red")):
        g = old[(old.m == m) & (old.qscale == 1.0) & (old.radius == "cold")]
        ax[1].loglog(g.eps, g.f_max.clip(upper=1e3), "--", color=col, lw=0.8, label=f"18к classical ({'disk' if m > 1e25 else 'halo'})")
    ax[1].axhline(1, color="gray", lw=0.5); ax[1].set_ylim(1e-3, 1e2); ax[1].set_xlabel("ε"); ax[1].set_ylabel("f limit (95%)")
    ax[1].legend(fontsize=6)
    plt.tight_layout(); plt.savefig("figures/degenerate_heating.png", dpi=120)
    print("saved figures/degenerate_heating.png")


if __name__ == "__main__":
    D = main()
    if "--no-rerun" not in sys.argv:
        L = rerun(D)
        plot(D, L)
