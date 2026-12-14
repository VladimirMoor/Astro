"""Empirical significance of the Halpha+[NII] EW in each DESI spectrum: the same index (55 A window,
side bands 20-100 A away) slid across 5600-8900 A in the same spectrum, avoiding +-60 A around Halpha.
z = (EW_Ha - median) / (robust sigma of the slid EWs)."""
import pickle, sys, numpy as np
from astropy.table import Table
sys.path.insert(0, "scripts"); L = __import__("importlib")
def ew(wl, fl, iv, c):
    win, b1, b2 = (c - 23, c + 32), (c - 123, c - 43), (c + 47, c + 127)
    s = (((wl > b1[0]) & (wl < b1[1])) | ((wl > b2[0]) & (wl < b2[1]))) & (iv > 0)
    w = (wl > win[0]) & (wl < win[1]) & (iv > 0)
    if s.sum() < 30 or w.sum() < 30: return np.nan
    p = np.polyfit(wl[s], fl[s], 1, w=np.sqrt(iv[s])); cont = np.polyval(p, wl[w])
    return np.sum((fl[w] - cont) * np.gradient(wl[w])) / np.mean(cont)
recs = pickle.load(open("data/spectra/desi_dr1_sparcl.pkl", "rb"))
T = Table.read("data/desi_dr1_lines.fits"); zz = []
for r in recs:
    wl, fl, iv = map(np.asarray, (r["wavelength"], r["flux"], r["ivar"])); iv = np.where(np.asarray(r["mask"]) == 0, iv, 0)
    e0 = ew(wl, fl, iv, 6563)
    off = [ew(wl, fl, iv, c) for c in np.arange(5600, 8900, 7) if abs(c - 6563) > 60]
    off = np.array([x for x in off if np.isfinite(x)]); med = np.median(off); sig = 1.4826 * np.median(abs(off - med))
    zz.append((int(r["targetid"]), e0, sig, (e0 - med) / sig, 3 * sig + max(med, 0)))
for tid, e0, sig, z, lim in sorted(zz, key=lambda x: -x[3]):
    sid = T["source_id"][T["targetid"] == tid][0]
    print(f"{sid}  EW(Ha+NII) = {e0:6.2f} A   empirical sigma = {sig:4.2f} A   z = {z:5.2f}   3-sigma limit = {lim:4.1f} A")
t = Table(rows=zz, names=["targetid", "EW_Ha_A", "sig_emp_A", "z_emp", "EW_lim3_A"]); t.write("data/desi_dr1_halpha_selfcal.fits", overwrite=True)
