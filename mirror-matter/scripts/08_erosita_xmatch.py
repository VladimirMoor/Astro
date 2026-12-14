"""Cross-match Gaia candidate lists with the eROSITA-DE DR2 (eRASS:3) main catalogue.

Isolated cool white dwarfs within 100 pc are not expected to be X-ray sources; a mirror star
should emit soft X-rays from dark-photon conversion in its hot core (Curtin & Setford 2019).
Gaia positions are propagated to epoch 2020.5 (mid eRASS1-3). Chance coincidences are
estimated by repeating the match with positions shifted by +/-2 arcmin.

Usage: python scripts/08_erosita_xmatch.py data/dr3_subwd.fits [more lists...]
"""
import sys, os
import numpy as np
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

EROS = "data/eRASS3_Main_v1.3.fits.gz"
EPOCH_X = 2020.5

def load_eros():
    cache = "data/erass3_slim.fits"
    if os.path.exists(cache):
        return Table.read(cache)
    e = Table.read(EROS, hdu=1)
    keep = [c for c in ["IAUNAME", "RA", "DEC", "POS_ERR", "ML_FLUX_1", "ML_FLUX_ERR_1", "DET_LIKE_0", "EXT"] if c in e.colnames]
    e = e[keep]; e.write(cache, overwrite=True)
    return e

def propagate(t, ref_epoch):
    dt = EPOCH_X - ref_epoch
    dec = np.asarray(t["dec"]) + np.asarray(t["pmdec"]) * dt / 3.6e6
    ra = np.asarray(t["ra"]) + np.asarray(t["pmra"]) * dt / 3.6e6 / np.cos(np.radians(np.asarray(t["dec"])))
    return SkyCoord(ra * u.deg, dec * u.deg)

def in_footprint(c):
    l = c.galactic.l.deg
    return (l > 179.944) & (l < 359.944)

def xmatch(c, e, ex, nsig=3.0, sys_err=1.0):
    idx, d2d, _ = c.match_to_catalog_sky(ex)
    r = nsig * np.hypot(np.asarray(e["POS_ERR"])[idx], sys_err)
    ok = d2d.arcsec < np.maximum(r, 5.0)
    return idx, d2d.arcsec, ok

if __name__ == "__main__":
    e = load_eros(); ex = SkyCoord(np.asarray(e["RA"]) * u.deg, np.asarray(e["DEC"]) * u.deg)
    print("eRASS:3 main:", len(e), "sources")
    for f in sys.argv[1:]:
        t = Table.read(f)
        ref = 2017.5 if "dr4" in os.path.basename(f) else 2016.0
        c = propagate(t, ref); fp = in_footprint(c)
        idx, sep, ok = xmatch(c, e, ex)
        ok &= fp
        shifts = []
        for dra, ddec in [(2, 0), (-2, 0), (0, 2), (0, -2)]:
            cs = c.spherical_offsets_by(dra * u.arcmin, ddec * u.arcmin)
            shifts.append(np.sum(xmatch(cs, e, ex)[2] & fp))
        print(f"{os.path.basename(f)}: {len(t)} objects, {fp.sum()} in eROSITA-DE footprint, "
              f"{ok.sum()} matched; expected chance matches {np.mean(shifts):.2f}")
        t["ero_in_fp"] = fp; t["ero_match"] = ok; t["ero_sep_arcsec"] = sep
        for col in ["IAUNAME", "ML_FLUX_1", "DET_LIKE_0", "POS_ERR"]:
            if col in e.colnames:
                t["ero_" + col] = e[col][idx]
        t.write(f.replace(".fits", "_ero.fits"), overwrite=True)
        for row in t[ok]:
            print("   ", row["source_id"], f"sep={row['ero_sep_arcsec']:.1f}\"", f"F={row['ero_ML_FLUX_1']:.2e}",
                  f"DL={row['ero_DET_LIKE_0']:.1f}", f"BP-RP={row['bp_rp']:.2f} MG={row['MG']:.2f}")
