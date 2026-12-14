"""Bondi-nugget hypothesis, part 25: independent checks of the Born-approximation heating of section 18n.

1. Normalisation against measured-and-tabulated data: NIST ESTAR collision stopping power of electrons in hydrogen
   (data/external/nist_estar/hydrogen.txt, 10 keV - 1 GeV, I = 19.2 eV for H2). The ICRU 37 (Rohrlich-Carlson) formula
   coded with the same constants as script 54 (e, m_e, a0) must reproduce it; this checks the prefactor
   4 pi e^4 / (m v^2) shared by all channels.
2. Nuclear channel: the q-integral int dq/q [1 - (1 + q^2 a0^2/4)^-2]^2 of script 54 (trapezoid in ln q) versus
   adaptive quadrature.
3. Mirror electron -> bound H electron: script 54 uses a single mean excitation energy I = 15.0 eV and a lower
   cutoff I/(hbar v). Here the exact dipole oscillator-strength distribution of atomic hydrogen (discrete Lyman lines
   and the continuum, sum = 1) is used at small q (q < q_s) and the Bethe sum rule above q_s, with the mirror-plasma
   screening D(q) and the threshold E < kinetic energy of the projectile. Checks: I from the distribution
   (exact value 14.99 eV), and the screened, Maxwell-averaged channel E_b versus script 54 for all rho_core.
4. Mirror and ordinary electrons are distinguishable: the maximum energy transfer is the full projectile energy
   (ln(m v^2/I)), not E/2 as in Moller scattering (ln(1.166 E/I) in the Bethe-Moller form). The size of this choice
   is printed.
Outputs: data/born_check.csv, data/born_check.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.integrate import quad  # noqa: E402

sys.path.insert(0, "scripts")
s54 = importlib.import_module("54_born_channels")
s52 = s54.s52
KB, ME, MP, HB, QE, A0, EV, AMU = s54.KB, s54.ME, s54.MP, s54.HB, s54.QE, s54.A0, s54.EV, s54.AMU
CL = 2.99792458e10
RY = 13.6057 * EV
NA = 6.02214e23


def estar_check():
    t = np.loadtxt("data/external/nist_estar/hydrogen.txt", usecols=(0, 1))
    mc2 = ME * CL**2
    I = 19.2 * EV
    out = []
    for E_mev, S_tab in t[:12]:
        T = E_mev * 1.602177e-6
        tau = T / mc2
        g = tau + 1
        b2 = 1 - 1 / g**2
        F = 1 - b2 + (tau**2 / 8 - (2 * tau + 1) * np.log(2)) / (tau + 1) ** 2
        re = QE**2 / mc2
        S = 2 * np.pi * re**2 * mc2 * NA * 1.0 / 1.008 / b2 * (np.log(tau**2 * (tau + 2) / (2 * (I / mc2) ** 2)) + F)
        S_mev = S / 1.602177e-6
        out.append((E_mev * 1e3, S_tab, S_mev))
    print("1. ICRU 37 formula with the script-54 constants vs NIST ESTAR (hydrogen, MeV cm^2/g):")
    for e, a, b in out:
        print(f"   {e:6.1f} keV: ESTAR {a:.4g}, formula {b:.4g}, ratio {b / a:.4f}")
    r = np.array([b / a for _, a, b in out])
    print(f"   ratio over 10-60 keV: {r.min():.4f}-{r.max():.4f}")
    return r


def nuclear_integral_check():
    print("\n2. nuclear q-integral int dq/q [1-(1+q^2 a0^2/4)^-2]^2: script-54 trapezoid vs adaptive quadrature")
    res = []
    for v_kms in (100, 300, 500, 1000):
        v = v_kms * 1e5
        qmax = 2 * (MP / 2) * v / HB
        a = s54._Lint(1e-3 / A0, qmax, lambda q: (1 - (1 + (q * A0) ** 2 / 4) ** -2) ** 2)
        b = quad(lambda lx: (1 - (1 + np.exp(2 * lx) * A0**2 / 4) ** -2) ** 2, np.log(1e-3 / A0), np.log(qmax), limit=400)[0]
        res.append(a / b)
        print(f"   v {v_kms:5d} km/s: q_max a0 = {qmax * A0:.3g}; script 54 {a:.6g}, quad {b:.6g}, ratio {a / b:.5f}")
    return np.array(res)


def h_oscillator_strengths(nmax=400, ne=4000):
    """Dipole oscillator strengths of atomic hydrogen from the ground state: discrete (n >= 2) and continuum."""
    n = np.arange(2, nmax + 1, dtype=float)
    f_n = np.exp(8 * np.log(2) + 5 * np.log(n) + (2 * n - 4) * np.log(n - 1) - np.log(3) - (2 * n + 4) * np.log(n + 1))
    E_n = RY * (1 - 1 / n**2)
    k = np.logspace(-3, 3, ne)                       # continuum: E = Ry (1 + k^2)
    E_c = RY * (1 + k**2)
    dfdE = 2**7 / (3 * RY) * np.exp(-4 * np.arctan(k) / k) / ((1 + k**2) ** 4 * (1 - np.exp(-2 * np.pi / k)))
    dE = np.gradient(E_c)
    f_c = dfdE * dE
    E = np.r_[E_n, E_c]
    f = np.r_[f_n, f_c]
    return E, f


def electron_channel_check():
    E, f = h_oscillator_strengths()
    I = np.exp(np.sum(f * np.log(E)) / np.sum(f))
    print(f"\n3. H dipole oscillator strengths: sum f = {f.sum():.4f} (exact 1), mean excitation I = {I / EV:.3f} eV "
          f"(exact 14.99 eV; script 54 uses 15.0)")
    rows = []
    for rf in (0.01, 0.1, 1.0, 10.0, 100.0):
        rho = rf * s54.RHO_SUN
        k = s54.debye_k(rho, s54.T_CORE, s54.X_M, False)
        D = lambda q: (q * q / (q * q + k * k)) ** 2
        qs = 0.3 / A0

        def L_exact(v):
            Ek = 0.5 * ME * v * v
            ok = E < Ek
            if not ok.any():
                return 0.0
            qmax = ME * v / HB
            low = 0.0
            # dipole part: sum_E f(E) int_{E/(hbar v)}^{q_s} D dq/q, done on a coarse E grid by binning f
            Eb = np.logspace(np.log10(E[ok].min()), np.log10(E[ok].max()), 80)
            idx = np.clip(np.searchsorted(Eb, E[ok]) - 1, 0, len(Eb) - 2)
            fb = np.bincount(idx, weights=f[ok], minlength=len(Eb) - 1)
            Ec = np.sqrt(Eb[:-1] * Eb[1:])
            for e_, f_ in zip(Ec, fb):
                q1 = e_ / (HB * v)
                if f_ > 0 and q1 < qs:
                    low += f_ * s54._Lint(q1, qs, D)
            high = s54._Lint(max(qs, I / (HB * v)), qmax, D) * min(1.0, f[ok].sum())
            return low + high

        def L_54(v):
            if 0.5 * ME * v * v <= s54.DE_MIN:
                return 0.0
            return s54._Lint(s54.I_H / (HB * v), ME * v / HB, D)
        a = s54.maxwell_avg(ME, s54.T_CORE, L_exact)
        b = s54.maxwell_avg(ME, s54.T_CORE, L_54)
        rows.append(dict(rho_core=rf, k_D_a0=k * A0, Eb_ratio_exact_over_54=a / b))
        print(f"   rho_core {rf:6g}: k_D a0 = {k * A0:.3g}; screened <L> exact-f / script 54 = {a / b:.4f}", flush=True)
    return pd.DataFrame(rows)


def moller_choice():
    E = 1.5 * KB * s54.T_CORE
    I = s54.I_H
    a, b = np.log(2 * E / I), np.log(1.166 * E / I)
    print(f"\n4. distinguishable (ln(m v^2/I) = {a:.2f}) vs Moller-like (ln(1.166 E/I) = {b:.2f}) at <E> = {E / EV / 1e3:.2f} keV:"
          f" ratio {b / a:.3f} (unscreened; with screening the lower cutoff k_D dominates and the difference shrinks)")
    return b / a


def main():
    r1 = estar_check()
    r2 = nuclear_integral_check()
    D = electron_channel_check()
    m = moller_choice()
    B = pd.read_csv("data/born_channels.csv")
    D = D.merge(B[["rho_core", "N", "Eb_e", "Ib", "S", "K_neutral"]], on="rho_core")
    D["K_checked"] = D.N + D.Eb_e * D.Eb_ratio_exact_over_54 + D.Ib     # Eb_e of script 54 already includes S
    D["threshold_shift"] = np.sqrt(D.K_neutral / D.K_checked)
    D.to_csv("data/born_check.csv", index=False)
    print("\nK of section 18n vs K with the exact H oscillator strengths (neutral nugget):")
    print(D[["rho_core", "K_neutral", "K_checked", "threshold_shift"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nsummary: ESTAR normalisation {r1.min():.3f}-{r1.max():.3f}; nuclear integral {r2.min():.4f}-{r2.max():.4f}; "
          f"Moller-type choice would lower the electron channel by <= {100 * (1 - m):.0f}%")


if __name__ == "__main__":
    main()
