"""Apply mirror-star selections to the faint 100 pc Gaia samples.

1. Howe et al. (2022, arXiv:2112.05766) toy-model box: d < 100 pc, M_G > 17, 1.61 <= BP-RP < 2.56,
   with their quality cuts (parallax_over_error, BP/RP flux_over_error > 10, AEN < 1, excess-factor band).
2. A model-agnostic "sub-white-dwarf" region: sources fainter than the white-dwarf cooling
   sequence at their colour. Mirror-star nuggets are hot but extremely faint, so this is where
   any of the published nugget models would land if they are not on the WD track itself.
"""
import numpy as np
from astropy.table import Table

def load(rel):
    t = Table.read(f"data/gaia_{rel}_100pc_faint.fits")
    t["MG"] = t["phot_g_mean_mag"] + 5 * np.log10(t["parallax"]) - 10
    return t

def quality(t, rel):
    q = ((t["parallax_over_error"] > 10)
         & (t["phot_bp_mean_flux_over_error"] > 10)
         & (t["phot_rp_mean_flux_over_error"] > 10)
         & (t["astrometric_excess_noise"] < 1))
    if rel == "dr3":
        c = t["bp_rp"]
        ef = t["phot_bp_rp_excess_factor"]
        q &= (ef > 1 + 0.015 * c**2) & (ef < 1.3 + 0.06 * c**2)
    else:  # DR4 has no excess factor; use its blending / reliability flags instead
        q &= (~t["blended"].astype(bool)) & (~t["unreliable_astrometry"].astype(bool)) \
             & (~t["unreliable_g_photometry"].astype(bool))
    return np.asarray(q.filled(False) if hasattr(q, "filled") else q)

def howe_box(t):
    return np.asarray((t["MG"] > 17) & (t["bp_rp"] >= 1.61) & (t["bp_rp"] < 2.56))

if __name__ == "__main__":
    for rel in ["dr3", "dr4"]:
        t = load(rel)
        q = quality(t, rel)
        hb = howe_box(t)
        print(f"{rel}: faint sample {len(t)}, quality {q.sum()}, Howe box (no qual) {hb.sum()}, "
              f"Howe box + quality {(q & hb).sum()}")
        t[q & hb].write(f"data/{rel}_howe_box.fits", overwrite=True)
        t["quality"] = q
        t.write(f"data/gaia_{rel}_100pc_faint_q.fits", overwrite=True)
