"""Per-object X-ray luminosity upper limits for objects without an eROSITA counterpart.

Local flux limit = 5th percentile of ML_FLUX_1 (0.2-2.3 keV) among eRASS:3 point sources within
1 deg of the position (a proxy for the local detection limit; the official upper-limit server
would be the rigorous route). L_X < 4 pi d^2 F_lim with d = 1/parallax.
"""
import numpy as np
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

e = Table.read("data/erass3_slim.fits")
e = e[np.asarray(e["EXT"]) == 0] if "EXT" in e.colnames else e
ex = SkyCoord(np.asarray(e["RA"]) * u.deg, np.asarray(e["DEC"]) * u.deg)
flux = np.asarray(e["ML_FLUX_1"])
t = Table.read("data/dr3_subwd_ero.fits")
t = t[np.asarray(t["ero_in_fp"]) & ~np.asarray(t["ero_match"])]
c = SkyCoord(np.asarray(t["ra"]) * u.deg, np.asarray(t["dec"]) * u.deg)
idxc, idxe, _, _ = ex.search_around_sky(c, 1 * u.deg)
flim = np.array([np.nanpercentile(flux[idxe[idxc == i]], 5) if np.sum(idxc == i) > 20 else np.nan for i in range(len(t))])
d_cm = 1000.0 / np.asarray(t["parallax"]) * 3.0857e18
t["F_lim"] = flim; t["LX_lim"] = 4 * np.pi * d_cm**2 * flim
t["dist_pc"] = 1000.0 / np.asarray(t["parallax"])
t["Lopt_Lsun"] = 10 ** (-0.4 * (np.asarray(t["MG"]) - 4.67))  # rough, G-band, M_G,sun = 4.67
t.write("data/dr3_subwd_xray_limits.fits", overwrite=True)
print(f"{len(t)} objects; F_lim median {np.nanmedian(flim):.1e} (range {np.nanmin(flim):.1e}-{np.nanmax(flim):.1e}) erg/s/cm2")
print(f"L_X < median {np.nanmedian(t['LX_lim']):.1e}, range {np.nanmin(t['LX_lim']):.1e}-{np.nanmax(t['LX_lim']):.1e} erg/s")
print(f"L_X/L_opt(G) < median {np.nanmedian(t['LX_lim'] / (t['Lopt_Lsun'] * 3.828e33)):.2f}")
