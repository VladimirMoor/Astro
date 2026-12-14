"""Emission-line search in archival DESI DR1 spectra of the DR4 sub-white-dwarf objects.
Lines expected from a mirror-star nugget (Armstrong+2023): Halpha+[NII] 6548/6563/6583, Hbeta, [OIII] 4959/5007,
[SII] 6716/6731, [OII] 3727/3729. EW from a linear continuum fit to side bands; 1-sigma error from ivar.
Unresolved lines are assumed (nugget gas at ~1e4 K: ~10 km/s, far below the DESI resolution)."""
import pickle, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table, join

LINES = {  # name: (line window [A], blue side band, red side band)
    "Ha+NII": ((6540, 6595), (6440, 6520), (6610, 6690)),
    "Hb":     ((4851, 4871), (4800, 4840), (4880, 4920)),
    "OIII":   ((4952, 5014), (4900, 4945), (5025, 5070)),
    "SII":    ((6708, 6740), (6650, 6700), (6750, 6800)),
    "OII":    ((3722, 3734), (3680, 3715), (3740, 3775)),
}

def ew(wl, fl, iv, win, b1, b2):
    s = ((wl > b1[0]) & (wl < b1[1])) | ((wl > b2[0]) & (wl < b2[1]))
    w = (wl > win[0]) & (wl < win[1])
    s &= iv > 0; w &= iv > 0
    if s.sum() < 10 or w.sum() < 5:
        return np.nan, np.nan, np.nan
    p = np.polyfit(wl[s], fl[s], 1, w=np.sqrt(iv[s]))
    cont = np.polyval(p, wl[w]); cmean = np.mean(cont)
    resid = fl[s] - np.polyval(p, wl[s]); scat = np.std(resid) * np.sqrt(np.mean(iv[s]))  # >1 if ivar underestimates noise
    dl = np.gradient(wl[w])
    F = np.sum((fl[w] - cont) * dl)
    eF = np.sqrt(np.sum(dl**2 / iv[w])) * max(scat, 1.0)
    return F / cmean, eF / abs(cmean), cmean  # EW [A] (emission positive), its error, continuum level

recs = pickle.load(open("data/spectra/desi_dr1_sparcl.pkl", "rb"))
xm = Table.read("data/spec_desi_dr1.fits")
sub = Table.read("data/dr4_subwd.fits")
rows = []
for r in recs:
    wl, fl, iv = np.asarray(r["wavelength"]), np.asarray(r["flux"]), np.asarray(r["ivar"])
    iv = np.where(np.asarray(r["mask"]) == 0, iv, 0)
    m = xm[(xm["targetid"] == r["targetid"])][0]
    o = sub[sub["dr3_source_id"] == m["dr3_source_id"]][0]
    snr = np.nanmedian((fl * np.sqrt(iv))[(wl > 6000) & (wl < 7000) & (iv > 0)])
    row = dict(source_id=int(o["source_id"]), dr3_source_id=int(m["dr3_source_id"]), targetid=int(r["targetid"]),
               program=r["program"], spectype=r["spectype"], z=r["redshift"], sep_arcsec=float(m["distance"]),
               G=float(o["phot_g_mean_mag"]), bp_rp=float(o["bp_rp"]), MG=float(o["MG"]), snr_r=snr)
    for k, (win, b1, b2) in LINES.items():
        e, de, c = ew(wl, fl, iv, win, b1, b2)
        row[f"EW_{k}"], row[f"eEW_{k}"] = e, de
    rows.append(row)
T = Table(rows=rows); T.sort("source_id")
T.write("data/desi_dr1_lines.fits", overwrite=True)
for c in T.colnames:
    if T[c].dtype.kind == "f": T[c].info.format = ".2f"
T["z"].info.format = ".4f"
T["source_id", "program", "spectype", "z", "sep_arcsec", "G", "bp_rp", "MG", "snr_r", "EW_Ha+NII", "eEW_Ha+NII", "EW_Hb", "eEW_Hb", "EW_OIII", "eEW_OIII", "EW_SII", "eEW_SII"].pprint(max_lines=-1, max_width=250)

# figure: all spectra, smoothed, with line markers
n = len(recs); fig, axes = plt.subplots(n, 1, figsize=(12, 1.6 * n), sharex=True)
for ax, r in zip(axes, sorted(recs, key=lambda r: int(r["targetid"]))):
    wl, fl, iv = np.asarray(r["wavelength"]), np.asarray(r["flux"]), np.asarray(r["ivar"])
    k = np.ones(15) / 15; ax.plot(wl, np.convolve(fl, k, "same"), lw=0.6, color="k")
    ax.plot(wl, np.convolve(np.asarray(r["model"]), k, "same"), lw=0.6, color="tab:red", alpha=0.6)
    for x in [3727, 4861, 5007, 6563, 6724]: ax.axvline(x, color="tab:blue", lw=0.4, ls=":")
    m = xm[xm["targetid"] == r["targetid"]][0]
    ax.text(0.01, 0.8, f"DR3 {m['dr3_source_id']}  {r['program']}  redrock: {r['spectype']} z={r['redshift']:.3f}", transform=ax.transAxes, fontsize=7)
    lo, hi = np.nanpercentile(np.convolve(fl, k, "same")[200:-200], [1, 99]); ax.set_ylim(lo - 0.2 * abs(hi), hi * 1.3)
    ax.tick_params(labelsize=6)
axes[-1].set_xlabel("wavelength [Å]"); plt.tight_layout(); plt.savefig("figures/desi_spectra_subwd.png", dpi=110)
print("saved figures/desi_spectra_subwd.png")
