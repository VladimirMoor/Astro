"""Same emission-line measurement as scripts 19-20, for the SDSS DR17 (SDSS/BOSS) spectra of the sub-WD objects."""
import pickle, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table
LINES = {"Ha+NII": ((6540, 6595), (6440, 6520), (6610, 6690)), "Hb": ((4851, 4871), (4800, 4840), (4880, 4920)),
         "OIII": ((4952, 5014), (4900, 4945), (5025, 5070)), "SII": ((6708, 6740), (6650, 6700), (6750, 6800))}
def ew(wl, fl, iv, win, b1, b2):
    s = (((wl > b1[0]) & (wl < b1[1])) | ((wl > b2[0]) & (wl < b2[1]))) & (iv > 0)
    w = (wl > win[0]) & (wl < win[1]) & (iv > 0)
    if s.sum() < 10 or w.sum() < 5: return np.nan, np.nan
    p = np.polyfit(wl[s], fl[s], 1, w=np.sqrt(iv[s])); cont = np.polyval(p, wl[w]); cm = np.mean(cont)
    scat = np.std(fl[s] - np.polyval(p, wl[s])) * np.sqrt(np.mean(iv[s])); dl = np.gradient(wl[w])
    return np.sum((fl[w] - cont) * dl) / cm, np.sqrt(np.sum(dl**2 / iv[w])) * max(scat, 1) / abs(cm)
def selfcal(wl, fl, iv):
    vals = []
    for c in np.arange(5600, 8900, 7):
        if abs(c - 6563) <= 60: continue
        e, _ = ew(wl, fl, iv, (c - 23, c + 32), (c - 123, c - 43), (c + 47, c + 127))
        if np.isfinite(e): vals.append(e)
    v = np.array(vals); med = np.median(v); return med, 1.4826 * np.median(abs(v - med))
recs = pickle.load(open("data/spectra/sdss_dr17_sparcl.pkl", "rb"))
S = Table.read("data/spec_sdss_dr17.fits"); sub = Table.read("data/dr4_subwd.fits"); desi = Table.read("data/desi_dr1_lines.fits")
rows = []
for r in recs:
    wl, fl, iv = map(np.asarray, (r["wavelength"], r["flux"], r["ivar"])); iv = np.where(np.asarray(r["mask"]) == 0, iv, 0)
    m = S[S["specobjid"] == int(r["specid"])][0]; o = sub[sub["source_id"] == m["source_id"]][0]
    row = dict(source_id=int(m["source_id"]), plate=int(m["plate"]), mjd=int(m["mjd"]), fiber=int(m["fiberid"]),
               pipe=f"{m['class']} {m['subclass']}".strip(), G=float(o["phot_g_mean_mag"]), bp_rp=float(o["bp_rp"]), MG=float(o["MG"]),
               in_desi=int(m["source_id"]) in set(desi["source_id"]))
    for k, (win, b1, b2) in LINES.items(): row[f"EW_{k}"], row[f"eEW_{k}"] = ew(wl, fl, iv, win, b1, b2)
    med, sig = selfcal(wl, fl, iv); row["sig_emp"] = sig; row["z_emp"] = (row["EW_Ha+NII"] - med) / sig
    row["EW_lim3"] = 3 * sig + max(med, 0); rows.append(row)
T = Table(rows=rows); T.sort("z_emp"); T.write("data/sdss_dr17_lines.fits", overwrite=True)
for c in T.colnames:
    if T[c].dtype.kind == "f": T[c].info.format = ".2f"
T["source_id", "plate", "mjd", "pipe", "in_desi", "G", "bp_rp", "MG", "EW_Ha+NII", "sig_emp", "z_emp", "EW_lim3", "EW_Hb", "eEW_Hb", "EW_SII", "eEW_SII"].pprint(max_lines=-1, max_width=250)
n = len(recs); fig, axes = plt.subplots(n, 1, figsize=(12, 1.6 * n), sharex=True)
for ax, r in zip(axes, recs):
    wl, fl = np.asarray(r["wavelength"]), np.asarray(r["flux"]); k = np.ones(9) / 9
    sm = np.convolve(fl, k, "same"); ax.plot(wl, sm, "k", lw=0.6); ax.plot(wl, np.convolve(np.asarray(r["model"]), k, "same"), "tab:red", lw=0.6, alpha=0.6)
    for x in [4861, 5007, 6563, 6724]: ax.axvline(x, color="tab:blue", lw=0.4, ls=":")
    m = S[S["specobjid"] == int(r["specid"])][0]
    ax.text(0.01, 0.8, f"DR4 {m['source_id']}  SDSS {m['plate']}-{m['mjd']}-{m['fiberid']}  pipeline: {m['class']} {m['subclass']}", transform=ax.transAxes, fontsize=7)
    lo, hi = np.nanpercentile(sm[100:-100], [1, 99]); ax.set_ylim(lo - 0.2 * abs(hi), hi * 1.3); ax.tick_params(labelsize=6)
axes[-1].set_xlabel("wavelength [Å]"); plt.tight_layout(); plt.savefig("figures/sdss_spectra_subwd.png", dpi=110)
print("saved figures/sdss_spectra_subwd.png")
