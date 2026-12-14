"""Metal absorption expected from an optically thick nugget photosphere (ISM abundances, log g ~ 3-6, T ~ 4000-7000 K):
Na I D 5890/5896, Mg I b 5167-5184, Ca II H&K 3934/3968, Ca II triplet 8498/8542/8662. White dwarfs (log g ~ 8, cool DC)
show none of these. Absorption EW positive here. Telluric-free windows only."""
import pickle, numpy as np
from astropy.table import Table
W = {"NaD": ((5883, 5903), (5840, 5875), (5910, 5945)), "Mgb": ((5160, 5192), (5120, 5155), (5195, 5225)),
     "CaHK": ((3925, 3975), (3880, 3915), (3985, 4020)), "CaT": ((8490, 8670), (8440, 8485), (8680, 8720))}
def ew(wl, fl, iv, win, b1, b2):
    s = (((wl > b1[0]) & (wl < b1[1])) | ((wl > b2[0]) & (wl < b2[1]))) & (iv > 0); w = (wl > win[0]) & (wl < win[1]) & (iv > 0)
    if s.sum() < 10 or w.sum() < 5: return np.nan, np.nan
    p = np.polyfit(wl[s], fl[s], 1, w=np.sqrt(iv[s])); cont = np.polyval(p, wl[w]); cm = np.mean(cont); dl = np.gradient(wl[w])
    scat = max(np.std(fl[s] - np.polyval(p, wl[s])) * np.sqrt(np.mean(iv[s])), 1)
    return -np.sum((fl[w] - cont) * dl) / cm, np.sqrt(np.sum(dl**2 / iv[w])) * scat / abs(cm)
rows = []
dl = Table.read("data/desi_dr1_lines.fits"); sl = Table.read("data/spec_sdss_dr17.fits")
for src, fn in [("DESI", "data/spectra/desi_dr1_sparcl.pkl"), ("SDSS", "data/spectra/sdss_dr17_sparcl.pkl")]:
    for r in pickle.load(open(fn, "rb")):
        wl, fl, iv = map(np.asarray, (r["wavelength"], r["flux"], r["ivar"])); iv = np.where(np.asarray(r["mask"]) == 0, iv, 0)
        sid = (dl["source_id"][dl["targetid"] == r["targetid"]][0] if src == "DESI" else sl["source_id"][sl["specobjid"] == int(r["specid"])][0])
        row = dict(src=src, source_id=int(sid))
        for k, v in W.items():
            e, de = ew(wl, fl, iv, *v); row[k] = e; row["e" + k] = de; row["sig_" + k] = e / de if de else np.nan
        rows.append(row)
T = Table(rows=rows); T.sort("sig_Mgb", reverse=True)
for c in T.colnames:
    if T[c].dtype.kind == "f": T[c].info.format = ".2f"
T.pprint(max_lines=-1, max_width=250); T.write("data/archival_metal_lines.fits", overwrite=True)
