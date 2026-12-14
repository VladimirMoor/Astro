"""Bondi-nugget hypothesis, part 18: nuggets inside the degenerate helium cores of mirror RED GIANTS.

After the main sequence a mirror star of 0.9-2 Msun has a degenerate helium core (rho' ~ 1e5 - 1e6 g/cm^3,
T' ~ 2e7 - 8e7 K) for a few hundred Myr. The nugget (mass collected on the main sequence: 4e27 g disk, 4e23 g halo)
sits in it, like in a mirror white dwarf (section 18k) but in a hotter, less dense core.
  * structure: script 50 solver (degenerate + thermal pressure in the harmonic potential omega^2 = 4/3 pi G rho'),
    isothermal at T';
  * heating: published rate x the composition/screening factor of script 54 evaluated for a pure mirror-helium core
    at (rho', T') (nuclear channel; the mirror-electron channel is Pauli-blocked there); per gram of nugget
    q = 0.45 eps^2 (rho'/rho_sun) X / m_H sqrt(1.5e7/T') x factor;
  * photosphere: diffusion of the heat through the cool outer column, F = sqrt(8 sigma T'^4 q / (3 kappa)),
    kappa = 0.34, capped by q m / (4 pi R^2) and sigma T'^4 (as in script 50). The giant's core does not cool on
    this time scale (it is heated by shell burning), unlike a mirror white dwarf;
  * number: mirror giants per unit f have the same number per unit stellar mass as ordinary giants in the DR4
    100 pc sample (M_G < 2.5, BP-RP > 0.85 from the bright histogram), i.e. one giant per m_eff = rho_* / n_giant of
    stellar mass; this m_eff enters counts.f_max in place of the mirror-star mass.
Outputs: data/mirror_giants.csv, data/mirror_giants.log
"""
import importlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "scripts")
import counts  # noqa: E402

w = importlib.import_module("50_mirror_wd_nuggets")
s54 = importlib.import_module("54_born_channels")

SIG, MH, RHO_SUN, RHO_STAR = 5.6704e-5, 1.6726e-24, 150.0, 0.043


def main():
    w.em._bb = w.em._load_bb()
    g = (counts.HM < 2.5) & (counts.HC > 0.85)
    n_g = counts.HN[g].sum() / (4 / 3 * np.pi * 100.0**3)
    m_eff = RHO_STAR / n_g
    print(f"ordinary giants within 100 pc (M_G < 2.5, BP-RP > 0.85): {counts.HN[g].sum():.0f}, density {n_g:.2e} pc^-3, "
          f"one per {m_eff:.0f} Msun of stars; mirror giants within 100 pc per unit f: {0.0101 / m_eff * 4.19e6:.0f}")
    rows = []
    for rho_c in (1e5, 1e6):
        w.RHO_WD = rho_c
        w.OMEGA2 = 4 / 3 * np.pi * w.G * rho_c
        for T in (2e7, 5e7, 8e7):
            c = s54.channels(rho_c / RHO_SUN, T=T, X=0.0)
            fac = c["N"] / c["N_ref"]
            for m, kin in ((4e27, "disk"), (4e23, "halo")):
                R = w.radius(m, T)
                for eps in np.logspace(-17, -10, 15):
                    q = 0.45 * eps**2 * (rho_c / RHO_SUN) * 0.70 / (MH / 1e3) * 1e4 * np.sqrt(1.5e7 / T) * fac
                    F = min(np.sqrt(8 * SIG * T**4 * q / (3 * 0.34)), q * m / (4 * np.pi * R**2), SIG * T**4)
                    Tn = (F / SIG) ** 0.25
                    MG, BR = w.em._bb(Tn, R / 100)
                    f, n = counts.f_max(MG, BR, m_ms=m_eff)
                    rows.append(dict(rho_core=rho_c, T_core=T, kin=kin, m=m, eps=eps, factor=fac, R_km=R / 1e5, T_n=Tn,
                                     L_Lsun=4 * np.pi * R**2 * F / 3.828e33, MG=MG, BR=BR, n_obs=n, f_max=f))
            print(f"  rho' {rho_c:.0e}, T' {T:.0e}: heating factor (He' core, screened) {fac:.2f}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv("data/mirror_giants.csv", index=False)
    pd.set_option("display.width", 220)
    print("\n95% f limits from mirror giants (rows eps; columns rho', T'):")
    for kin in ("disk", "halo"):
        P = D[D.kin == kin].pivot_table(index="eps", columns=["rho_core", "T_core"], values="f_max")
        print(f"\n{kin}:")
        print(P.to_string(float_format=lambda v: f"{v:.2g}"))
    print("\nexample photometry (rho' 1e5, T' 5e7, disk): " + "; ".join(
        f"eps {r.eps:.0e}: T_n {r.T_n:.0f} K, R {r.R_km:.0f} km, M_G {r.MG:.1f}, BR {r.BR:.2f}"
        for _, r in D[(D.rho_core == 1e5) & (D.T_core == 5e7) & (D.kin == "disk")].iloc[::2].iterrows()))


if __name__ == "__main__":
    main()
