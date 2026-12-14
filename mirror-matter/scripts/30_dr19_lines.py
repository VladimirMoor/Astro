"""Emission/absorption measurement for SDSS-V DR19 (Astra mwmStar) BOSS spectra
of the sub-WD objects, with the same windows and self-calibration as scripts 19-22.

Input : data/spectra/sdss_dr19/mwmStar-*.fits
Output: data/sdss_dr19_lines.fits, figures/sdss_dr19_spectra_subwd.png
"""
import glob

import matplotlib
import numpy as np
from astropy.io import fits
from astropy.table import Table

matplotlib.use("Agg")
import matplotlib.pyplot as plt

src = open("scripts/22_sdss_lines.py").read().split("recs = pickle.load")[0]
ns = {}
exec(src, ns)  # reuse LINES, ew(), selfcal() without running the DR17 part
LINES, ew, selfcal = ns["LINES"], ns["ew"], ns["selfcal"]

# Broad Balmer absorption windows (DA diagnostics), same convention as script 25
BROAD = {"Ha_abs": ((6523, 6603), (6400, 6480), (6650, 6730)),
         "Hb_abs": ((4821, 4901), (4740, 4800), (4920, 4980))}


def vac2air(w):
    s2 = (1e4 / w) ** 2
    return w / (1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2))


sub = Table.read("data/dr4_subwd.fits")
rows, plot = [], []
for f in sorted(glob.glob("data/spectra/sdss_dr19/mwmStar-*.fits")):
    h = fits.open(f)
    for ext in ("BOSS/APO", "BOSS/LCO"):
        d = h[ext].data
        if d is None or len(d) == 0:
            continue
        r = d[0]
        wl = vac2air(np.asarray(r["wavelength"], float))
        fl = np.asarray(r["flux"], float)
        # Astra pixel_flags in a single-visit coadd mark ~25% of pixels (incl. all of
        # 6400-6750 Å) with informational bits (16-26) while ivar stays > 0 and the flux
        # is well behaved; we therefore only use ivar > 0 and finite flux.
        iv = np.where(np.isfinite(fl), np.asarray(r["ivar"], float), 0)
        sid = int(r["sdss_id"])
        b = Table.read("data/sdss_dr19_boss_allstar.fits")
        g3 = int(b[b["sdss_id"] == sid]["gaia_dr3_source_id"][0])
        o = sub[sub["dr3_source_id"] == g3][0]
        row = dict(source_id=int(o["source_id"]), sdss_id=sid, telescope=ext,
                   mjd=int(r["min_mjd"]), snr=float(r["snr"]),
                   G=float(o["phot_g_mean_mag"]), bp_rp=float(o["bp_rp"]), MG=float(o["MG"]))
        for k, (win, b1, b2) in {**LINES, **BROAD}.items():
            row[f"EW_{k}"], row[f"eEW_{k}"] = ew(wl, fl, iv, win, b1, b2)
        med, sig = selfcal(wl, fl, iv)
        row["sig_emp"] = sig
        row["z_emp"] = (row["EW_Ha+NII"] - med) / sig
        row["EW_lim3"] = 3 * sig + max(med, 0)
        rows.append(row)
        plot.append((wl, fl, iv, row))

T = Table(rows=rows)
T.write("data/sdss_dr19_lines.fits", overwrite=True)
for c in T.colnames:
    if T[c].dtype.kind == "f":
        T[c].info.format = ".2f"
T.pprint(max_lines=-1, max_width=300)

fig, axes = plt.subplots(len(plot), 2, figsize=(13, 2.6 * len(plot)), squeeze=False,
                         gridspec_kw=dict(width_ratios=[3, 1]))
for (wl, fl, iv, row), (a, z) in zip(plot, axes):
    k = np.ones(9) / 9
    sm = np.convolve(np.where(iv > 0, fl, np.nan), k, "same")
    for ax in (a, z):
        ax.plot(wl, sm, "k", lw=0.6)
        for x in [4861, 5007, 6563, 6724]:
            ax.axvline(x, color="tab:blue", lw=0.4, ls=":")
        ax.tick_params(labelsize=7)
    z.set_xlim(6400, 6750)
    lo, hi = np.nanpercentile(sm[200:-200], [1, 99])
    a.set_ylim(lo - 0.3 * abs(hi), hi * 1.4)
    z.set_ylim(lo - 0.3 * abs(hi), hi * 1.4)
    a.text(0.01, 0.85, f"DR4 {row['source_id']}  SDSS-V {row['telescope']} MJD {row['mjd']}  "
           f"S/N {row['snr']:.1f}  EW(Hα abs, 80 Å) {row['EW_Ha_abs']:.1f}±{row['eEW_Ha_abs']:.1f} Å",
           transform=a.transAxes, fontsize=7)
axes[-1, 0].set_xlabel("air wavelength [Å]")
axes[-1, 1].set_xlabel("Hα region [Å]")
plt.tight_layout()
plt.savefig("figures/sdss_dr19_spectra_subwd.png", dpi=110)
print("saved figures/sdss_dr19_spectra_subwd.png")
