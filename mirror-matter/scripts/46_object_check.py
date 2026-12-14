"""Bondi-nugget hypothesis, part 6: the one unexplained source of the saturated-nugget region, and Roman coverage.

Object: Gaia DR3 4302247750933025024 (= WDJ193955.06+093219.39), hot gap, RUWE 1.08, SIMBAD 'WD?'.
1. Literature fit: HST COS UV spectroscopy of DA white dwarfs, Sahu+2023 (VizieR J/MNRAS/526/5800).
2. Infrared excess flagged by Lai+2021 / Madurga+2024: blackbody at the UV Teff scaled to PS1 g, r, i versus 2MASS/AllWISE,
   and the Gaia DR4 neighbours that 2MASS/WISE cannot resolve.
3. Surface gravity a nugget would have at the same CMD point (mirror-core gravity inside R_photo).
4. Roman (launched 2026-08-30, first images 2026-12-07): the list of script 45 against the seven first-image fields.
VizieR via the Harvard mirror (the CDS one returned 404); Gaia DR4 TAP. Output: printed, data/object_check.log.
"""
import io

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

GID = 4302247750933025024
RA16, DE16, PMRA, PMDE = 294.979632, 9.538645, 40.944569, -15.63691    # Gaia DR4, epoch 2016.0
C2000 = SkyCoord((RA16 - PMRA / 3.6e6 / np.cos(np.radians(DE16)) * 16.0) * u.deg, (DE16 - PMDE / 3.6e6 * 16.0) * u.deg)
RHO_SUN_CORE = 150.0  # g/cm3, solar central density used for rho_core
G_CGS, RSUN = 6.674e-8, 6.957e10


def vizier(cat, r=3.0):
    v = Vizier(columns=["**"], row_limit=5)
    v.VIZIER_SERVER = "vizier.cfa.harvard.edu"
    t = v.query_region(C2000, radius=r * u.arcsec, catalog=cat)
    return t[0][0] if len(t) else None


def bnu(lam_um, T):
    h, k, c = 6.626e-34, 1.381e-23, 2.998e8
    nu = c / (lam_um * 1e-6)
    return nu**3 / np.expm1(h * nu / (k * T))


def main():
    s = vizier("J/MNRAS/526/5800")
    T, logg, mass = float(s["Teffmont"]), float(s["loggmont"]), float(s["Massmont"])
    print(f"Sahu+2023 (HST COS, DA): {s['WDJ']}  Teff = {T:.0f} ± {float(s['e_Teffmont']):.0f} K, log g = {logg:.2f} ± "
          f"{float(s['e_loggmont']):.2f}, M = {mass:.2f} Msun, cooling age {float(s['tAgemont']):.0f} Myr, chi2 = {float(s['chi2']):.2f}")

    ps, tm, aw = vizier("II/349"), vizier("II/246"), vizier("II/328")
    opt = {"g": (0.481, float(ps["gmag"])), "r": (0.617, float(ps["rmag"])), "i": (0.752, float(ps["imag"]))}
    scale = np.mean([3631 * 10 ** (-0.4 * m) / bnu(l, T) for l, m in opt.values()])
    ir = {"J": (1.235, 1594, float(tm["Jmag"]), float(tm["e_Jmag"])), "H": (1.662, 1024, float(tm["Hmag"]), float(tm["e_Hmag"])),
          "W1": (3.35, 309.5, float(aw["W1mag"]), float(aw["e_W1mag"])), "W2": (4.60, 171.8, float(aw["W2mag"]), float(aw["e_W2mag"]))}
    print("\ninfrared versus a blackbody at the UV Teff scaled to PS1 g, r, i:")
    pred = {}
    for b, (lam, zp, m, e) in ir.items():
        pred[b] = -2.5 * np.log10(scale * bnu(lam, T) / zp)
        print(f"  {b}: observed {m:.2f} ± {e:.2f}, expected {pred[b]:.2f}, excess {pred[b] - m:+.2f} mag")

    q = f"""SELECT source_id, phot_g_mean_mag, bp_rp, parallax,
        DISTANCE(POINT(ra, dec), POINT({RA16}, {DE16})) * 3600 AS sep
        FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({RA16}, {DE16}, 10. / 3600)) ORDER BY sep"""
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
    nb = pd.read_csv(io.StringIO(r.text))
    print("\nGaia DR4 sources within 10\":")
    print(nb.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    # the neighbour's infrared magnitudes from typical colours of a BP-RP = 1.3 star (G-J ~ 1.45, J-W1 ~ 0.67)
    n1 = nb.iloc[1]
    Jn, W1n = n1.phot_g_mean_mag - 1.45, n1.phot_g_mean_mag - 1.45 - 0.67
    add = lambda a, b: -2.5 * np.log10(10 ** (-0.4 * a) + 10 ** (-0.4 * b))
    print(f"\nneighbour at {n1.sep:.2f}\": J ~ {Jn:.2f}, W1 ~ {W1n:.2f}; white dwarf + neighbour: J ~ {add(pred['J'], Jn):.2f} "
          f"(observed {ir['J'][2]:.2f}), W1 ~ {add(pred['W1'], W1n):.2f} (observed {ir['W1'][2]:.2f})")

    # gravity a nugget would have here: mirror-core mass inside R_photo (uniform core), R from flux + parallax at Teff
    R = 0.0145 * RSUN    # saturated model points matching this source: R = 0.0141-0.0145 Rsun, T = 18700-19300 K
    print("\nnugget surface gravity at R = 0.0145 Rsun:")
    for rho in (10, 100):
        M = 4 / 3 * np.pi * R**3 * rho * RHO_SUN_CORE
        print(f"  rho_core = {rho:3d} rho_sun: log g = {np.log10(G_CGS * M / R**2):.2f}   (measured {logg:.2f})")

    D = pd.read_csv("data/saturated_region.csv")
    S = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg)
    F = {"Carina Nebula": (161.27, -59.87, 1.5), "LMC bar": (80.89, -69.76, 2.0), "Galactic centre, 28 fields": (266.42, -29.01, 2.0),
         "beta Car, coronagraph": (138.30, -69.72, 0.1), "Fornax A": (50.67, -37.21, 0.5), "Abell 3128": (52.47, -52.58, 0.5),
         "Orion Nebula, 8 fields": (83.82, -5.39, 1.0)}
    print("\nRoman first-image fields (generous radii) versus the 4139 sources of the saturated-nugget region:")
    for k, (ra, de, rad) in F.items():
        sep = S.separation(SkyCoord(ra * u.deg, de * u.deg)).deg
        w = np.where(sep < rad)[0]
        print(f"  {k}: {len(w)} within {rad} deg (nearest {sep.min():.2f} deg)"
              + "".join(f"; {D.source_id[i]} {D.cls[i]}" for i in w))
    print(f"  target to nearest field centre: {SkyCoord(RA16 * u.deg, DE16 * u.deg).separation(SkyCoord([f[0] for f in F.values()] * u.deg, [f[1] for f in F.values()] * u.deg)).deg.min():.1f} deg")


if __name__ == "__main__":
    main()
