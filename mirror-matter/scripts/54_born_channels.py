"""Bondi-nugget hypothesis, part 14: heating channels from first principles (first Born approximation).

With kinetic mixing every mirror-SM interaction is eps times a Coulomb one, so the first Born approximation is exact
to order eps^2 (the expansion parameter is eps Z Z' alpha c / v << 1; classical closest-approach arguments do not
apply). The energy-transfer rate to one ordinary H atom from mirror particles of species j (density n_j, charge Z_j,
mass m_j, Maxwellian at T') is
    Gamma_j = eps^2 n_j < 4 pi e^4 Z_j^2 / (m_T v) * L_j(v) >,   L_j(v) = int dq/q  W_j(q)            (hbar = 1 in q)
where m_T is the mass of the ordinary particle that takes the energy and W_j(q) <= 1 collects every screening and
form factor. Channels (H atom, atomic units for q: 1/a0):
  N   mirror nuclei -> H atom, elastic recoil: m_T = m_H, W = [1 - (1 + q^2/4)^-2]^2 (exact H form factor: the atom is
      neutral at small q) x D(q), q up to 2 mu v.  Without D this is the Curtin & Setford / Armstrong rate.
  Eb  mirror electrons -> bound H electron (excitation + ionisation): m_T = m_e, Bethe sum rule with mean excitation
      energy I = 15.0 eV: q from I/v to q_max = m_e v (equal masses; energy transfer <= projectile energy), W = D(q).
  Ib  mirror nuclei -> bound H electron: heavy slow projectile, q from I/v to 2 m_e v, open only for
      2 m_e v^2 > 10.2 eV (tail of the Maxwellian).
D(q) = [q^2/(q^2 + k_D^2)]^2 is the screening of the projectile by the mirror plasma itself (missing in the papers).
For the slow nuclei k_D includes mirror electrons and ions; for the fast mirror electrons only the mirror electrons
can follow ("e" screening), the full static value is a check ("e+i"). Degenerate mirror electrons: the Debye
temperature is replaced by sqrt(T^2 + (2/3 T_F)^2), and the electron channel is multiplied by the Pauli factor S
of script 52.
Ionised nugget gas (where it is): Ef mirror e -> free e (same as Eb with I -> 0, so the same within the log),
If mirror nuclei -> free e (Spitzer form of script 53, T_n-dependent, upper case).
The enhancement K = (sum of channels) / (channel N for pure mirror hydrogen without D) is applied to the thresholds
of script 53 (data/electron_channels_feff.csv: f vs eps_eff, eps_eff = eps sqrt(K)).
Outputs: data/born_channels.csv, data/born_thresholds.csv, data/born_channels.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import quad  # noqa: E402

sys.path.insert(0, "scripts")
s52 = importlib.import_module("52_degenerate_heating")
s53 = importlib.import_module("53_electron_channels")

KB, ME, MP, HB, QE, A0 = 1.3807e-16, 9.1094e-28, 1.6726e-24, 1.0546e-27, 4.8032e-10, 5.2918e-9
EV, AMU = 1.602e-12, 1.6605e-24
I_H, DE_MIN = 15.0 * EV, 10.2 * EV
T_CORE, X_M, RHO_SUN = 1.5e7, 0.35, 150.0


def debye_k(rho, T, X, with_ions=True):
    """Inverse screening length [1/cm] of the mirror core."""
    ne = rho * (1 + X) / 2 / AMU
    pF = HB * (3 * np.pi**2 * ne) ** (1 / 3)
    TF = s52._eps(pF) / KB
    Te = np.sqrt(T**2 + (2 / 3 * TF) ** 2)
    k2 = 4 * np.pi * QE**2 * ne / (KB * Te)
    if with_ions:
        k2 += 4 * np.pi * QE**2 * (rho * X / AMU + rho * (1 - X) / 4 / AMU * 4) / (KB * T)
    return np.sqrt(k2)


def _Lint(q1, q2, W):
    if q2 <= q1:
        return 0.0
    return quad(lambda lq: W(np.exp(lq)), np.log(q1), np.log(q2), limit=200)[0]


def maxwell_avg(m, T, fun, nv=60):
    """< fun(v) / v > over a Maxwellian of particles of mass m (speed distribution)."""
    vt = np.sqrt(2 * KB * T / m)
    x = np.linspace(0.02, 5.0, nv)
    w = x * x * np.exp(-x * x)
    vals = np.array([fun(xi * vt) / (xi * vt) for xi in x])
    return np.trapezoid(w * vals, x) / np.trapezoid(w, x)


def channels(rho_f, T=T_CORE, X=X_M):
    rho = rho_f * RHO_SUN
    k_ei = debye_k(rho, T, X, True)
    k_e = debye_k(rho, T, X, False)
    ka = 1 / A0

    def D(q, k):
        return (q * q / (q * q + k * k)) ** 2

    def Wn(q, k=None):
        f = (1 - (1 + (q * A0) ** 2 / 4) ** -2) ** 2
        return f * (D(q, k) if k is not None else 1.0)

    pref = 4 * np.pi * QE**4
    out = {}
    # N, reference: pure mirror hydrogen, no plasma screening
    mu = MP / 2
    ref = (rho / AMU) * pref / MP * maxwell_avg(MP, T, lambda v: _Lint(1e-3 * ka, 2 * mu * v / HB, Wn))
    out["N_ref"] = ref
    # N with real composition and plasma screening
    tot = 0.0
    tot_noD = 0.0
    for Z, A, xm in ((1, 1, X), (2, 4, 1 - X)):
        n = rho * xm / (A * AMU)
        mu = MP * A * MP / (MP + A * MP)
        tot += n * Z**2 * pref / MP * maxwell_avg(A * MP, T, lambda v: _Lint(1e-3 * ka, 2 * mu * v / HB, lambda q: Wn(q, k_ei)))
        tot_noD += n * Z**2 * pref / MP * maxwell_avg(A * MP, T, lambda v: _Lint(1e-3 * ka, 2 * mu * v / HB, Wn))
    out["N"] = tot
    out["N_noD"] = tot_noD
    # Eb: mirror electrons -> bound electron
    ne = rho * (1 + X) / 2 / AMU
    for lab, k in (("Eb_e", k_e), ("Eb_ei", k_ei), ("Eb_noD", None)):
        def L(v, k=k):
            if 0.5 * ME * v * v <= DE_MIN:
                return 0.0
            W = (lambda q: D(q, k)) if k is not None else (lambda q: 1.0)
            return _Lint(I_H / (HB * v), ME * v / HB, W)
        out[lab] = ne * pref / ME * maxwell_avg(ME, T, L)
    # Ib: mirror nuclei -> bound electron (heavy, slow)
    tot = 0.0
    for Z, A, xm in ((1, 1, X), (2, 4, 1 - X)):
        n = rho * xm / (A * AMU)

        def L(v):
            if 2 * ME * v * v <= DE_MIN:
                return 0.0
            return _Lint(I_H / (HB * v), 2 * ME * v / HB, lambda q: D(q, k_ei))
        tot += n * Z**2 * pref / ME * maxwell_avg(A * MP, T, L)
    out["Ib"] = tot
    S, tt = s52.suppression(rho, T, mu_e=2 / (1 + X))
    out.update(S=S, T_over_TF=tt, lambda_D_e=1 / k_e, lambda_D_ei=1 / k_ei)
    return out


def main():
    print("Born-approximation heating channels per ordinary H atom (T' = 1.5e7 K, X' = 0.35), in units of the")
    print("nuclear rate for pure mirror hydrogen without plasma screening (= the Curtin & Setford / Armstrong formula):")
    ref_check = None
    rows = []
    for rf in (0.01, 0.1, 1.0, 10.0, 100.0):
        c = channels(rf)
        r = c["N_ref"]
        if rf == 1.0:
            ref_check = r / 1e7 / 0.45     # W per eps^2 vs the published 0.45 W
        row = dict(rho_core=rf, S=c["S"], T_over_TF=c["T_over_TF"], lambda_D_e_a0=c["lambda_D_e"] / A0,
                   lambda_D_ei_a0=c["lambda_D_ei"] / A0, N=c["N"] / r, N_noD=c["N_noD"] / r,
                   Eb_e=c["Eb_e"] / r * c["S"], Eb_ei=c["Eb_ei"] / r * c["S"], Eb_noD=c["Eb_noD"] / r * c["S"],
                   Ib=c["Ib"] / r)
        row["K_neutral"] = row["N"] + row["Eb_e"] + row["Ib"]
        row["K_neutral_lo"] = row["N"] + row["Eb_ei"] + row["Ib"]
        row["K_ionised_hi"] = row["N"] + row["Eb_e"] + s53.i_channel(1e5)
        rows.append(row)
        print(f"  rho_core {rf:6g}: lambda_D (e / e+i) = {row['lambda_D_e_a0']:.2f} / {row['lambda_D_ei_a0']:.2f} a0, S = {c['S']:.3g};"
              f" N {row['N']:.2f} (no screening {row['N_noD']:.2f}), mirror e->bound e {row['Eb_e']:.1f} "
              f"(e+i screening {row['Eb_ei']:.1f}, none {row['Eb_noD']:.1f}), ions->bound e {row['Ib']:.3f};"
              f"  K = {row['K_neutral']:.1f} (low {row['K_neutral_lo']:.1f}, ionised upper {row['K_ionised_hi']:.1f})", flush=True)
    print(f"\ncalibration: the reference rate at the solar centre is {ref_check:.2f} x the published 0.45 eps^2 W per H atom")
    B = pd.DataFrame(rows)
    B.to_csv("data/born_channels.csv", index=False)

    A = pd.read_csv("data/electron_channels_feff.csv")

    def thr(g):
        g = g.sort_values("eps")
        ok = (g.f_max < 1).values
        i = len(ok)
        while i > 0 and ok[i - 1]:
            i -= 1
        return g.eps.values[i] if i < len(ok) else np.nan

    out = []
    for (rho, kin), g in A.groupby(["rho_core", "kin"]):
        t = thr(g)
        b = B[B.rho_core == rho].iloc[0]
        out.append(dict(rho_core=rho, kin=kin, published=t, born_low=t / np.sqrt(b.K_neutral_lo),
                        born=t / np.sqrt(b.K_neutral), born_ionised_upper=t / np.sqrt(b.K_ionised_hi)))
    O = pd.DataFrame(out)
    O.to_csv("data/born_thresholds.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nsmallest eps with f < 1 for all larger eps (10 Gyr, conduction+e); eps_eff grid starts at 1e-16:")
    print(O.to_string(index=False, float_format=lambda x: f"{x:.1e}"))


if __name__ == "__main__":
    main()
