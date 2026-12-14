"""Self-calibrated line significance for XP spectra.

XP mean spectra of faint sources ring (basis-function wiggles), so the formal S/N of a line index
is meaningless. For each spectrum we compute the same index at off-line centres (520-940 nm, avoiding
Ha +/- 25 nm and the band edges) and express the Ha index as a z-score against that empirical null.
"""
import sys, numpy as np
from astropy.table import Table
sys.path.insert(0, "scripts"); xp = __import__("importlib").import_module("07_xp_halpha")

base = sys.argv[1] if len(sys.argv) > 1 else "dr3_subwd"
specs = np.load(f"data/{base}_xp_spectra.npy", allow_pickle=True)
rows = []
for sid, wl, fl, er in specs:
    ha = xp.line_index(wl, fl, er)[0]
    cs = [c for c in np.arange(520, 941, 3.0) if abs(c - 656.3) > 25]
    null = np.array([xp.line_index(wl, fl, er, c=c)[0] for c in cs])
    med, sd = np.median(null), 1.4826 * np.median(np.abs(null - np.median(null)))
    rows.append((int(sid), ha, (ha - med) / sd, np.mean(null > ha)))
t = Table(rows=rows, names=["input_id", "ha_ew_nm", "ha_z_self", "p_self"])
t.sort("ha_z_self", reverse=True)
t.write(f"data/{base}_xp_selfcal.fits", overwrite=True)
t[:10].pprint()
print("objects with p_self == 0 (Ha above every off-line window):", int(np.sum(t["p_self"] == 0)), "of", len(t))
print("expected by chance if Ha were a random window: ~%.1f" % (len(t) / (len(cs) + 1)))
