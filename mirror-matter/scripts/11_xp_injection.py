"""Injection test: smallest H-alpha emission equivalent width recovered at z_self > 3 in each XP spectrum.
The line is a Gaussian with FWHM 15 nm (approximate RP resolution at 656 nm) added to the sampled spectrum.
"""
import sys, numpy as np
from astropy.table import Table
sys.path.insert(0, "scripts"); xp = __import__("importlib").import_module("07_xp_halpha")
base = sys.argv[1] if len(sys.argv) > 1 else "dr3_subwd"
specs = np.load(f"data/{base}_xp_spectra.npy", allow_pickle=True)
sig = 15 / 2.355
def z_ha(wl, fl, er):
    ha = xp.line_index(wl, fl, er)[0]
    null = np.array([xp.line_index(wl, fl, er, c=c)[0] for c in np.arange(520, 941, 3.0) if abs(c - 656.3) > 25])
    return (ha - np.median(null)) / (1.4826 * np.median(np.abs(null - np.median(null))))
lims = []
for sid, wl, fl, er in specs:
    side = (np.abs(wl - 656.3) > 15) & (np.abs(wl - 656.3) < 40)
    cont = np.median(fl[side])
    lim = np.nan
    for ew in [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 80, 120]:
        line = cont * ew * np.exp(-0.5 * ((wl - 656.3) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
        if z_ha(wl, fl + line, er) > 3:
            lim = ew; break
    lims.append((int(sid), lim))
t = Table(rows=lims, names=["input_id", "ha_ew_limit_nm"]); t.write(f"data/{base}_xp_ewlimit.fits", overwrite=True)
v = np.asarray(t["ha_ew_limit_nm"], float)
print("EW limit (nm) at z>3: median %.0f, 16-84%%: %.0f-%.0f, not reached (>120 nm): %d" %
      (np.nanmedian(v), np.nanpercentile(v, 16), np.nanpercentile(v, 84), np.sum(np.isnan(v))))
