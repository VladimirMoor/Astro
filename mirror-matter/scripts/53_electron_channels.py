"""Bondi-nugget hypothesis, part 13: electron channels of the nugget heating, missing from the published rate.

Armstrong+2023 (Eq. 1, 5, 6; data/papers/armstrong2023) heat the nugget only through nucleus-nucleus collisions:
per ordinary target of mass m, Gamma = n' (2 pi eps^2 e^4 Z^2 Z'^2 / m) <1/v_rel> L. The same formula (it is the
stopping power of the mirror particles in the ordinary gas) applied to other pairs gives, per ordinary H atom:
  (N) nuclear channel with the real mirror-core composition X' = 0.35, Y' = 0.65: bracket sum eta' Z'^2/sqrt(A') = 1.65
      (the scripts so far used xi = 0.45 eps^2, i.e. bracket 1 = pure mirror hydrogen);
  (E) mirror electrons -> ordinary electrons (one per H). Mirror electrons are fast (v ~ 2.6e9 cm/s >> v_Bohr), so the
      Bethe form holds both for bound electrons, L = 2 ln(2 m_e v^2 / I), I = 13.6 eV, and for free ones,
      L = 2 ln(lambda_D m_e v / hbar). Relative to (N): (n'_e / n'_H) sqrt(m_p / m_e) L_e / L_HH'. In a degenerate
      mirror core this channel is multiplied by S(T'/T_F) of script 52 (Pauli blocking of the final states);
  (I) mirror nuclei -> FREE ordinary electrons, slow-projectile regime when the ordinary electrons are faster than
      the mirror nuclei (T_n > T' m_e / m_p ~ 8e3 K). Spitzer exchange: relative to (N) it is
      sum eta' Z'^2 / A' ... evaluated numerically below for T_n = 1e4 - 1e6 K; it acts only where the nugget gas is
      ionised, so it is an upper case.
Variants of the heating enhancement K = (true rate) / (0.45 eps^2 rate used before):
  "nuclear only"  K = 1.65;  "+e free" K = 1.65 + E_free S;  "+e bound" K = 1.65 + E_bound S;
  "+e +ions"      K = "+e bound" + I(T_n = 1e5 K) x 1 (fully ionised interior).
Everything in the earlier scripts depends on eps only through xi = 0.45 eps^2 (heating, H II feedback), so the
limits for enhancement K are the old ones at eps_eff = eps sqrt(K): thresholds move down by sqrt(K). Script 44 had
its grid starting at 1e-14; it is extended here down to eps_eff = 1e-16 (conduction+e bracket, which gives the same
f < 1 thresholds as the thermostat one).
Outputs: data/electron_channels.csv, data/electron_channels.log
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, "scripts")
import counts  # noqa: E402

s44 = importlib.import_module("44_saturation")
s52 = importlib.import_module("52_degenerate_heating")

KB, ME, MP, HB, QE = 1.3807e-16, 9.1094e-28, 1.6726e-24, 1.0546e-27, 4.8032e-10
A0, I_H, T_CORE, X_M = 5.2918e-9, 13.6 * 1.602e-12, 1.5e7, 0.35
RHO_SUN = 150.0


def L_HH(T=T_CORE):
    return s52.L_arm(MP / 2, MP, T, A0)


def bracket_nuc(X=X_M):
    return X * 1 / np.sqrt(1) + (1 - X) * 4 / np.sqrt(4)


def e_channel(rho_f, T=T_CORE, X=X_M):
    """(E) relative to the bracket-1 nuclear rate; returns (free, bound)."""
    rho = rho_f * RHO_SUN
    ne = rho * (1 + X) / 2 / 1.6605e-24
    v = np.sqrt(3 * KB * T / ME)
    lam = np.sqrt(KB * T / (4 * np.pi * ne * QE**2 * 2))          # electrons + ions, mirror plasma
    L_free = 2 * np.log(max(lam * ME * v / HB, np.e))
    L_bound = 2 * np.log(2 * ME * v * v / I_H)
    base = (1 + X) / 2 * np.sqrt(MP / ME) / L_HH(T)
    return base * L_free, base * L_bound


def i_channel(Tn, T=T_CORE, X=X_M):
    """(I) mirror nuclei -> free ordinary electrons at T_n, relative to the bracket-1 nuclear rate (Spitzer forms,
    same Coulomb logarithm). Nuclear reference: mirror H' -> cold ordinary proton."""
    def p(n2, Z2, m2, T2, m1, T1):
        return n2 * Z2**2 * (T2 - T1) / (m1 * m2 * (KB * T2 / m2 + KB * T1 / m1) ** 1.5)
    ref = p(1.0, 1, MP, T, MP, 0.0)
    tot = p(X, 1, MP, T, ME, Tn) + p((1 - X) / 4, 2, 4 * MP, T, ME, Tn)
    return tot / ref


def main():
    print("heating channels per ordinary H atom, relative to the rate used so far (0.45 eps^2, pure mirror H):")
    print(f"  nuclear, mirror X' = 0.35: {bracket_nuc():.2f}   (L_HH' = {L_HH():.1f})")
    rows = []
    for rf in (0.01, 0.1, 1.0, 10.0, 100.0):
        ef, eb = e_channel(rf)
        S, tt = s52.suppression(rf * RHO_SUN, T_CORE, mu_e=2 / (1 + X_M))
        ii = i_channel(1e5)
        K = {"nuclear only": bracket_nuc(), "+e free": bracket_nuc() + ef * S, "+e bound": bracket_nuc() + eb * S,
             "+e +ions": bracket_nuc() + eb * S + ii}
        rows.append(dict(rho_core=rf, S=S, T_over_TF=tt, E_free=ef, E_bound=eb, I_1e5=ii, **{f"K {k}": v for k, v in K.items()}))
        print(f"  rho_core {rf:6g}: T'/T_F {tt:.3g}, S {S:.3g}; e-channel free {ef:.1f} bound {eb:.1f} (x S); "
              f"ions->free e at T_n=1e5: {ii:.0f};  K = " + ", ".join(f"{k}: {v:.1f}" for k, v in K.items()), flush=True)
    print("  ions -> free electrons vs nugget temperature: " + ", ".join(f"T_n {t:.0e}: {i_channel(t):.0f}" for t in (1e4, 3e4, 1e5, 3e5, 1e6, 3e6)))
    Kt = pd.DataFrame(rows)
    Kt.to_csv("data/electron_channels.csv", index=False)

    # extension of script 44 below eps = 1e-14 (bracket conduction+e), in terms of eps_eff = eps sqrt(K)
    em = s44.em
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    dcorr = s44.correction()
    old = pd.read_csv("data/saturation.csv")
    old = old[old.bracket == "conduction+e"][["rho_core", "kin", "eps", "f_max"]]
    new = []
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for kin, kcode, duty in [("disk u=30", "u=30", 1.0), ("halo u=250", "u=250", 0.05)]:
            for eps in np.logspace(-16, -14.25, 8):
                logM = s44.fb.grow(eps, rho, c, kcode, duty, "PR", taus=(10.0,))[0]
                Lh = 0.45 * eps**2 * rho * s44.XH * (10**logM / 1e3) / s44.MH_KG / (s44.LSUN / 1e7)
                L = s44.L_floor(c, logM, Lh, rho, dcorr, electrons=True)
                f = np.inf
                if L >= 1e-11:
                    T, R = s44.TR(c, logM, L, rho, dcorr)
                    MG, BR = em._bb(T, R / s44.RSUN * s44.RSUN / 100)
                    f = counts.f_max(MG, BR)[0]
                new.append(dict(rho_core=rho, kin=kin, eps=eps, f_max=f))
        print(f"  extension rho_core {rho} done", flush=True)
    A = pd.concat([old, pd.DataFrame(new)]).sort_values(["rho_core", "kin", "eps"])
    A.to_csv("data/electron_channels_feff.csv", index=False)

    def thr(g, lim=1.0):
        g = g.sort_values("eps")
        ok = (g.f_max < lim).values
        i = len(ok)
        while i > 0 and ok[i - 1]:
            i -= 1
        return g.eps.values[i] if i < len(ok) else np.nan

    print("\nsmallest eps with f < 1 for all larger eps (10 Gyr, conduction+e bracket); grid of eps_eff starts at 1e-16:")
    out = []
    for (rho, kin), g in A.groupby(["rho_core", "kin"]):
        t = thr(g)
        k = Kt[Kt.rho_core == rho].iloc[0]
        d = dict(rho_core=rho, kin=kin, old=t)
        for v in ("nuclear only", "+e free", "+e bound", "+e +ions"):
            d[v] = t / np.sqrt(k[f"K {v}"])
        out.append(d)
    O = pd.DataFrame(out)
    pd.set_option("display.width", 200)
    print(O.to_string(index=False, float_format=lambda x: f"{x:.1e}"))
    O.to_csv("data/electron_channels_thresholds.csv", index=False)
    print("\nf_max vs eps_eff, disk (rho_core = 1) for reference:")
    g = A[(A.rho_core == 1.0) & (A.kin == "disk u=30")]
    print("  " + "  ".join(f"{e:.1e}:{f:.2g}" for e, f in zip(g.eps, g.f_max)))


if __name__ == "__main__":
    main()
