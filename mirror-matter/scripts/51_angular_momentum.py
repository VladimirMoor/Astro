"""Bondi-nugget hypothesis, part 11: does the captured gas reach the centre, or does angular momentum stop it?

Gas captured within the Bondi-Hoyle radius R_acc = 2 G M / (u^2 + c_s^2) carries specific angular momentum from the
structure of the interstellar medium across ~R_acc:
  * turbulence (Larson): sigma(l) = 1 km/s (l / 1 pc)^0.5, j_t ~ sigma(2 R_acc) R_acc;
  * density gradients: j_rho ~ (1/4) (delta rho / rho) u R_acc (Shapiro & Lightman 1976 style), delta rho/rho = 0.1 and 1.
It circularises at r_circ = j^2 / (G M(<r)). Inside the mirror star M(<r) is smaller (uniform core of the solar
central density for the estimate), so r_circ inside the star is found from j^2 = G M(<r) r.
If r_circ exceeds the nugget radius, the gas forms a cold disk (no ordinary light from the dark star; T ~ 20 K from
the interstellar radiation field) and drains on the viscous time t_visc = r^2 / (alpha c_s h), alpha = 1e-2...1e-6.
Also printed: the accretion luminosity G M Mdot / r_nugget (a floor for the nugget luminosity at eps -> 0).
Output: printed, data/angular_momentum.log
"""
import importlib
import sys

import numpy as np

sys.path.insert(0, "scripts")
b40 = importlib.import_module("40_bondi_nuggets")

G, MSUN, RSUN, AU, PC, KB, MH, YR, LSUN = 6.674e-8, 1.989e33, 6.957e10, 1.496e13, 3.086e18, 1.381e-16, 1.6726e-24, 3.156e7, 3.828e33
M = MSUN
RHO_C = 150.0


def m_enc(r):
    """Uniform core of the solar central density, capped at the stellar mass."""
    return min(4 / 3 * np.pi * r**3 * RHO_C, M)


def r_circ(j):
    lo, hi = 1e3, 1e17
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if j * j > G * m_enc(mid) * mid:
            lo = mid
        else:
            hi = mid
    return mid


def main():
    print("phase   u[km/s]  R_acc[AU]  j_turb   j(drho=0.1)  j(drho=1)  r_circ: turb / 0.1 / 1  [R_sun]   Mdot[g/s]")
    for ph, (n, T, ff, mu, fluid) in b40.PHASES.items():
        if not fluid:
            continue
        cs = np.sqrt(KB * T / (mu * MH))
        for u in (30e5, 250e5):
            Racc = 2 * G * M / (u**2 + cs**2)
            sig = 1e5 * np.sqrt(2 * Racc / PC)
            jt = sig * Racc
            j1 = 0.25 * 0.1 * u * Racc
            j2 = 0.25 * 1.0 * u * Racc
            rc = [r_circ(j) / RSUN for j in (jt, j1, j2)]
            md = b40.mdot_bhl(1.0, n, T, mu, u / 1e5)
            print(f"{ph:4s}  {u / 1e5:6.0f}  {Racc / AU:9.3f}  {jt:.1e}  {j1:.1e}  {j2:.1e}   "
                  + " / ".join(f"{x:.2g}" for x in rc) + f"   {md:.1e}")
    print("\nviscous drain time of a cold disk (T = 20 K, mu = 2.3) at r_circ around 1 Msun of dark mass:")
    cs = np.sqrt(KB * 20 / (2.3 * MH))
    for r in (1 * RSUN, 10 * RSUN, 100 * RSUN):
        vk = np.sqrt(G * M / r)
        h = cs / vk * r
        print(f"  r = {r / RSUN:5.0f} Rsun: " + "  ".join(f"alpha {a:.0e}: {r * r / (a * cs * h) / YR:.1e} yr" for a in (1e-2, 1e-4, 1e-6)))
    print("\naccretion luminosity floor, G M Mdot / r_nugget, disk-average Mdot (scripts 40) and inside a molecular cloud:")
    mean = sum(ff * b40.mdot_bhl(1.0, n, T, mu, 30.0) for ph, (n, T, ff, mu, fl) in b40.PHASES.items() if fl)
    mc = b40.mdot_bhl(1.0, 300.0, 15.0, 2.3, 30.0)
    for rn in (0.01, 0.1):
        print(f"  r_nugget = {rn} Rsun: mean {G * M * mean / (rn * RSUN) / LSUN:.1e} Lsun, inside a cloud {G * M * mc / (rn * RSUN) / LSUN:.1e} Lsun")


if __name__ == "__main__":
    main()
