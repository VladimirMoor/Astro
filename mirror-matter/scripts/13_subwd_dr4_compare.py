"""Sub-white-dwarf selection on DR4 (same method as DR3) and DR3 <-> DR4 comparison."""
import sys, numpy as np, pyvo
from astropy.table import Table
sys.path.insert(0, "scripts")
sel = __import__("importlib").import_module("02_select")
s6 = __import__("importlib").import_module("06_subwd_dr3")
TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

t4 = sel.load("dr4"); q4 = sel.quality(t4, "dr4"); p4 = s6.wd_seq_fit(t4, q4)
m4 = s6.subwd(t4, q4, p4); s4 = t4[m4]
print("DR4 WD-sequence fit M_G = %.3f*(BP-RP) + %.3f" % tuple(p4), "; sub-WD:", len(s4))
s4.write("data/dr4_subwd.fits", overwrite=True)

s3 = Table.read("data/dr3_subwd.fits")
ids = ",".join(str(int(x)) for x in s3["source_id"])
lk = TAP.search(f"""SELECT dr3_source_id, source_id FROM gaiadr4.dr3_neighbourhood
                    WHERE probable_match = 'true' AND dr3_source_id IN ({ids})""").to_table()
d3to4 = {int(a): int(b) for a, b in zip(lk["dr3_source_id"], lk["source_id"])}
set4 = set(int(x) for x in s4["source_id"])
both = [k for k, v in d3to4.items() if v in set4]
lost = [int(k) for k in s3["source_id"] if int(k) not in both]
new4 = set4 - set(d3to4.values())
print(f"DR3 sub-WD: {len(s3)}; matched in DR4: {len(d3to4)}; still sub-WD in DR4: {len(both)}; "
      f"dropped: {len(lost)}; new in DR4: {len(new4)}")

# why were DR3 objects dropped?
if lost:
    lid = ",".join(str(d3to4[k]) for k in lost if k in d3to4)
    if lid:
        w = TAP.search(f"""SELECT source_id, parallax, parallax_over_error, phot_g_mean_mag, bp_rp,
            phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error, astrometric_excess_noise,
            blended, unreliable_astrometry, unreliable_g_photometry
            FROM gaiadr4.gaia_source WHERE source_id IN ({lid})""").to_table()
        w["MG"] = w["phot_g_mean_mag"] + 5 * np.log10(np.clip(w["parallax"], 1e-3, None)) - 10
        w["dM"] = w["MG"] - np.polyval(p4, w["bp_rp"])
        w.write("data/dr3_subwd_dropped_in_dr4.fits", overwrite=True)
        w.pprint(max_lines=60, max_width=220)
new = s4[[int(x) in new4 for x in s4["source_id"]]]
new.sort("dM_below_wd", reverse=True); new.write("data/dr4_subwd_new.fits", overwrite=True)
print("\nNEW in DR4 (top 25 by depth below WD sequence):")
new["source_id", "phot_g_mean_mag", "bp_rp", "MG", "dM_below_wd", "parallax", "parallax_over_error", "ruwe"][:25].pprint(max_width=200)
