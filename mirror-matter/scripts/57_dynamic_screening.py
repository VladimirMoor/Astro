"""Bondi-nugget hypothesis, part 17: dynamic screening by the mirror plasma (replaces the static bracket of 18n).

In the fluctuation-dissipation form, the energy given to an ordinary target by the thermal mirror plasma is the bare
Born rate weighted, at each momentum transfer q and energy transfer hbar w, by 1/|eps'(q, w)|^2, the dielectric
function of the mirror plasma (the bare rate corresponds to eps' = 1). Maxwellian species s (mirror electrons with an
effective temperature sqrt(T^2 + (2/3 T_F)^2), mirror H and He nuclei):
    eps'(q, w) = 1 + sum_s (k_s / q)^2 [1 + zeta_s Z(zeta_s)],   zeta_s = w / (sqrt(2) q v_s),  v_s = sqrt(kT_s/m_s),
Z the plasma dispersion function, Z(z) = i sqrt(pi) w(z) (Faddeeva). w(q) per channel:
  nuclear (elastic recoil of the H atom): hbar w = (hbar q)^2 / (2 m_H) (static in practice);
  mirror e -> bound e: hbar w = max(I, (hbar q)^2 / (2 m_e)) (dipole region at ~I, Bethe ridge at large q).
Everything else as in script 54. K and thresholds are recomputed (neutral nugget; the ionised-nugget correction of
script 55 is scaled by the same change of the neutral K).
Outputs: data/dynamic_screening.csv, data/dynamic_screening_thresholds.csv, data/dynamic_screening.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import wofz  # noqa: E402

sys.path.insert(0, "scripts")
s54 = importlib.import_module("54_born_channels")
s52 = s54.s52

KB, ME, MP, HB, QE, A0, AMU, EV = s54.KB, s54.ME, s54.MP, s54.HB, s54.QE, s54.A0, s54.AMU, s54.EV
I_H, DE_MIN, T_CORE, X_M, RHO_SUN = s54.I_H, s54.DE_MIN, s54.T_CORE, s54.X_M, s54.RHO_SUN


def species(rho, T, X):
    ne = rho * (1 + X) / 2 / AMU
    pF = HB * (3 * np.pi**2 * ne) ** (1 / 3)
    TF = s52._eps(pF) / KB
    Te = np.sqrt(T**2 + (2 / 3 * TF) ** 2)
    out = [(ne, 1, ME, Te)]
    out.append((rho * X / AMU, 1, MP, T))
    out.append((rho * (1 - X) / 4 / AMU, 2, 4 * MP, T))
    return out


def inv_eps2(q, w, sp):
    e = 1.0 + 0j
    for n, Z, m, T in sp:
        k2 = 4 * np.pi * n * (Z * QE) ** 2 / (KB * T)
        v = np.sqrt(KB * T / m)
        z = w / (np.sqrt(2) * q * v)
        Zf = 1j * np.sqrt(np.pi) * wofz(z)
        e += k2 / q**2 * (1 + z * Zf)
    return 1 / abs(e) ** 2


def lint(q1, q2, W, n=160):
    if q2 <= q1:
        return 0.0
    lq = np.linspace(np.log(q1), np.log(q2), n)
    return np.trapezoid([W(np.exp(x)) for x in lq], lq)


def channels(rho_f, T=T_CORE, X=X_M):
    rho = rho_f * RHO_SUN
    sp = species(rho, T, X)
    ka = 1 / A0
    pref = 4 * np.pi * QE**4

    def Wn_atom(q):
        return (1 - (1 + (q * A0) ** 2 / 4) ** -2) ** 2

    mH = 1.6735e-24
    ref = (rho / AMU) * pref / MP * s54.maxwell_avg(MP, T, lambda v: lint(1e-3 * ka, 2 * (MP / 2) * v / HB, Wn_atom), nv=40)
    N = 0.0
    for Z, A, xm in ((1, 1, X), (2, 4, 1 - X)):
        n = rho * xm / (A * AMU)
        mu = MP * A * MP / (MP + A * MP)
        W = lambda q: Wn_atom(q) * inv_eps2(q, HB * q * q / (2 * mH), sp)
        N += n * Z**2 * pref / MP * s54.maxwell_avg(A * MP, T, lambda v: lint(1e-3 * ka, 2 * mu * v / HB, W), nv=40)
    ne = sp[0][0]

    def Le(v):
        if 0.5 * ME * v * v <= DE_MIN:
            return 0.0
        W = lambda q: inv_eps2(q, max(I_H, (HB * q) ** 2 / (2 * ME)) / HB, sp)
        return lint(I_H / (HB * v), ME * v / HB, W)
    E = ne * pref / ME * s54.maxwell_avg(ME, T, Le, nv=40)
    S, tt = s52.suppression(rho, T, mu_e=2 / (1 + X))
    return dict(N=N / ref, E=E / ref * S, S=S)


def main():
    B = pd.read_csv("data/born_channels.csv")
    rows = []
    print("dynamic screening vs the static bracket of section 18n (units of the published rate):")
    for rf in (0.01, 0.1, 1.0, 10.0, 100.0):
        c = channels(rf)
        b = B[B.rho_core == rf].iloc[0]
        K = c["N"] + c["E"] + b.Ib
        rows.append(dict(rho_core=rf, N_dyn=c["N"], E_dyn=c["E"], K_dyn=K, N_static=b.N, E_static_e=b.Eb_e,
                         E_static_ei=b.Eb_ei, K_static=b.K_neutral, K_static_lo=b.K_neutral_lo))
        print(f"  rho_core {rf:6g}: nuclear {c['N']:.2f} (static {b.N:.2f}); mirror e -> bound e {c['E']:.2f} "
              f"(static e {b.Eb_e:.2f}, e+i {b.Eb_ei:.2f});  K = {K:.2f} (static {b.K_neutral:.2f} / {b.K_neutral_lo:.2f})", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv("data/dynamic_screening.csv", index=False)
    T = pd.read_csv("data/nugget_ionization_thresholds.csv")
    out = []
    for _, r in T.iterrows():
        d = D[D.rho_core == r.rho_core].iloc[0]
        b = B[B.rho_core == r.rho_core].iloc[0]
        K_ion = r.K_eff * d.K_dyn / b.K_neutral
        out.append(dict(rho_core=r.rho_core, kin=r.kin, published=r.published, neutral_dyn=r.published / np.sqrt(d.K_dyn),
                        ionised_dyn=r.published / np.sqrt(max(K_ion, d.K_dyn)), K_neutral=d.K_dyn, K_ionised=max(K_ion, d.K_dyn)))
    O = pd.DataFrame(out)
    O.to_csv("data/dynamic_screening_thresholds.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nthresholds (smallest eps with f < 1 for all larger eps) with dynamic screening:")
    print(O.to_string(index=False, float_format=lambda v: f"{v:.2g}"))


if __name__ == "__main__":
    main()
