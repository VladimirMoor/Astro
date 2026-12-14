"""Bondi-nugget hypothesis, part 16: X-rays from the infall of captured gas (eps-independent), checked against eRASS:3.

Captured ordinary gas falls freely through the mirror star (it couples to mirror matter only through eps) and shocks
on the nugget. The energy released per gram is the depth of the potential at the centre, |Phi_c|, NOT G M / r_nugget
as written in section 18i (the mirror star is extended; that formula over-estimated the luminosity by ~20x for
r_nugget = 0.01 R_sun). |Phi_c| from the Lane-Emden n = 3 polytrope (a solar-like star), R(M) = M^0.8 R_sun.
L_acc = Mdot |Phi_c|, half of it emitted as X-rays from the post-shock gas at T_s = 3/16 mu m_p v_c^2 / k
(v_c = sqrt(2|Phi_c|)), the rest reprocessed by the nugget. Mdot: BHL inside a molecular cloud (u = 30 km/s).
Detectability in eRASS:3 (0.2-2.3 keV): thermal bremsstrahlung spectrum, photo-absorption by half the cloud column
(sigma(E) = 2.2e-22 (E/keV)^(-8/3) cm^2 per H, Morrison & McCammon-like), flux limit = 5th percentile of eRASS:3
ML_FLUX_1 (from data/erass3_slim.fits, ~9e-15 erg/s/cm^2).
Expected number of detectable mirror stars inside the nearby clouds in the eROSITA-DE half of the sky: n_* = f rho_DM
p_i / <M> for the Chabrier bins of script 36, times the cloud volume. Cloud masses and sizes are rough round numbers
(Ophiuchus, Lupus, Chamaeleon, Corona Australis, Orion A+B), stated in the log.
Outputs: data/infall_xray.csv, data/infall_xray.log
"""
import importlib
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.integrate import solve_ivp, quad

sys.path.insert(0, "scripts")
b40 = importlib.import_module("40_bondi_nuggets")
mf = importlib.import_module("36_mass_function")

G, MSUN, RSUN, MP, KB, PC, LSUN, KEV = 6.674e-8, 1.989e33, 6.957e10, 1.6726e-24, 1.3807e-16, 3.086e18, 3.828e33, 1.602e-9
RHO_DM = 0.0101
CLOUDS = [  # name, mass [Msun], radius [pc], distance [pc], column through half the cloud scale N_H / 1e21
    ("Ophiuchus", 1.0e4, 8.0, 140.0),
    ("Lupus", 1.0e4, 10.0, 155.0),
    ("Chamaeleon", 5.0e3, 8.0, 190.0),
    ("Corona Australis", 3.0e3, 5.0, 150.0),
    ("Orion A+B", 2.0e5, 25.0, 400.0),
]


def phi_c_n3():
    """|Phi_c| / (G M / R) for the n = 3 polytrope."""
    def f(x, y):
        return [y[1], -max(y[0], 0) ** 3 - 2 * y[1] / x]
    x0 = 1e-6
    s = solve_ivp(f, [x0, 10], [1 - x0**2 / 6, -x0 / 3], events=lambda x, y: y[0], rtol=1e-10, atol=1e-12, max_step=0.01)
    x1 = s.t_events[0][0]
    th1p = s.sol(x1)[1] if s.sol is not None else None
    # Phi_c - Phi_R = (n+1) K rho_c^(1/n) = 4 pi G rho_c alpha^2 = (G M / R) / (x1 |theta'(x1)|)
    s2 = solve_ivp(f, [x0, x1], [1 - x0**2 / 6, -x0 / 3], rtol=1e-10, atol=1e-12, dense_output=True)
    tp = abs(s2.sol(x1)[1])
    return 1 + 1 / (x1 * tp)


def band_fraction(T, NH):
    """Fraction of the bremsstrahlung luminosity in 0.2-2.3 keV after absorption by column NH."""
    kT = KB * T / KEV
    tot = quad(lambda E: np.exp(-E / kT), 1e-3, 50 * kT, limit=200)[0]
    band = quad(lambda E: np.exp(-E / kT) * np.exp(-NH * 2.2e-22 * E ** (-8 / 3)), 0.2, 2.3, limit=200)[0]
    return band / tot


def main():
    pc = phi_c_n3()
    print(f"n = 3 polytrope: |Phi_c| = {pc:.2f} G M / R")
    t = fits.open("data/erass3_slim.fits")[1].data["ML_FLUX_1"]
    flim = float(np.percentile(t[np.isfinite(t) & (t > 0)], 5))
    print(f"eRASS:3 flux limit (5th percentile of ML_FLUX_1): {flim:.2e} erg/s/cm^2")
    m, w, mmean = mf.chabrier_bins()
    rows = []
    print("\nmass  v_c[km/s]  T_s[K]   Mdot in cloud (n per cloud)   L_X[erg/s]")
    for name, Mc, Rc, d in CLOUDS:
        V = 4 / 3 * np.pi * Rc**3
        n = Mc * MSUN / (V * PC**3) / (1.4 * MP)
        NH = n * Rc * PC
        for mi, wi in zip(list(m) + [1.5, 2.0, 3.0], list(w) + [0, 0, 0]):
            R = mi**0.8 * RSUN
            phi = pc * G * mi * MSUN / R
            vc = np.sqrt(2 * phi)
            Ts = 3 / 16 * 0.6 * MP * vc**2 / KB
            md = b40.mdot_bhl(mi, n, 15.0, 2.3, 30.0)
            LX = 0.5 * md * phi
            fx = LX * band_fraction(Ts, NH) / (4 * np.pi * (d * PC) ** 2)
            dmax = np.sqrt(LX * band_fraction(Ts, NH) / (4 * np.pi * flim)) / PC
            nstar = RHO_DM * wi / mmean          # per unit f, per pc^3
            rows.append(dict(cloud=name, M_cloud=Mc, R_pc=Rc, d_pc=d, n_cloud=n, NH=NH, m=mi, v_c=vc / 1e5, T_s=Ts,
                             Mdot=md, L_X=LX, flux=fx, detectable=fx > flim, N_per_f=nstar * V * (fx > flim)))
    D = pd.DataFrame(rows)
    D.to_csv("data/infall_xray.csv", index=False)
    pd.set_option("display.width", 220)
    for name, g in D.groupby("cloud", sort=False):
        r = g.iloc[0]
        print(f"\n{name}: M = {r.M_cloud:.0e} Msun, R = {r.R_pc} pc, d = {r.d_pc} pc, mean n_H = {r.n_cloud:.0f} cm^-3, "
              f"N_H(half) = {r.NH:.1e}")
        for _, x in g.iterrows():
            print(f"  m {x.m:4.2f}: v_c {x.v_c:5.0f}  T_s {x.T_s:.1e}  Mdot {x.Mdot:.1e} g/s  L_X {x.L_X:.1e}  "
                  f"flux(0.2-2.3, absorbed) {x.flux:.1e}  {'DETECTABLE' if x.detectable else ''}")
    N = D.N_per_f.sum()
    print(f"\nexpected number of detectable mirror stars in these clouds per unit f (Chabrier 0.1-1 Msun): {N:.3g}")
    print("for comparison, all mirror stars (any luminosity) inside these clouds per unit f: "
          f"{sum(RHO_DM / mmean * 4 / 3 * np.pi * c[2] ** 3 for c in CLOUDS):.3g}")
    print("corrected section-18i numbers (1 Msun, u = 30 km/s): "
          f"inside a cloud of n = 300: L_acc = {b40.mdot_bhl(1, 300, 15, 2.3, 30) * pc * G * MSUN / RSUN / LSUN:.1e} Lsun; "
          f"disk average: {sum(ff * b40.mdot_bhl(1.0, nn, TT, mu, 30.0) for ph, (nn, TT, ff, mu, fl) in b40.PHASES.items() if fl) * pc * G * MSUN / RSUN / LSUN:.1e} Lsun")


if __name__ == "__main__":
    main()
