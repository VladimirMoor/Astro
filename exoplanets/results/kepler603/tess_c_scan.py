"""Kepler-603 c in TESS 2-min data (S74, 75, 81, 82): box scan of the 14.6-h, ~3900-ppm transit over
every epoch that falls in the data, from 3 d before to 4 d after the linear ephemeris (the N-body
forecast puts it 1-2 d late). Local quadratic baseline over +-1.2 durations outside the box.
"""
import glob
import numpy as np
from astropy.io import fits

P, T0 = 127.90735085784563, 246.4535881237121          # Kepler linear ephemeris of c (BKJD)
DUR, DEPTH = 14.59 / 24, 3934e-6
for fn in sorted(glob.glob("../../data/tess/mastDownload/TESS/*270948636*/*_lc.fits")):
    d = fits.getdata(fn, 1); sec = fits.getheader(fn)["SECTOR"]
    t = d["TIME"] + 2457000 - 2454833; f = d["PDCSAP_FLUX"]
    ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(f); t, f = t[ok], f[ok] / np.nanmedian(f[ok])
    n0, n1 = int(np.ceil((t.min() - 4 - T0) / P)), int(np.floor((t.max() + 3 - T0) / P))
    noise_h = np.std(f) / np.sqrt(30)
    print(f"S{sec}: BKJD {t.min():.1f}-{t.max():.1f}, rms {np.std(f)*1e6:.0f} ppm/2min (~{noise_h*1e6:.0f} ppm/h); epochs {list(range(n0, n1+1))}")
    for n in range(n0, n1 + 1):
        tl = T0 + n * P; rows = []
        for tc in np.arange(tl - 3, tl + 4, 0.05):
            inn = np.abs(t - tc) < DUR / 2
            side = (np.abs(t - tc) > DUR / 2 + 0.05) & (np.abs(t - tc) < 1.7 * DUR)
            if inn.sum() < 0.6 * DUR * 720 or side.sum() < 0.6 * DUR * 720: continue
            c = np.polyfit(t[side] - tc, f[side], 2)
            dep = np.polyval(c, 0) - f[inn].mean()
            err = np.std(f[side] - np.polyval(c, t[side] - tc)) / np.sqrt(inn.sum()) * 2.0   # x2 for red noise
            rows.append((tc, dep, err))
        if not rows:
            print(f"   epoch {n} (linear {tl:.2f}): not covered"); continue
        r = np.array(rows); cov = (r[:, 0].min() - tl, r[:, 0].max() - tl)
        i = np.argmax(r[:, 1] / r[:, 2])
        print(f"   epoch {n} (linear {tl:.2f}): coverage {cov[0]:+.1f}..{cov[1]:+.1f} d; best {r[i,0]:.2f} ({r[i,0]-tl:+.2f} d) depth "
              f"{r[i,1]*1e6:.0f} +- {r[i,2]*1e6:.0f} ppm; typical error {np.median(r[:,2])*1e6:.0f}; "
              f"a {DEPTH*1e6:.0f}-ppm transit is excluded (2 sigma) at {np.mean(r[:,1] + 2*r[:,2] < DEPTH)*100:.0f}% of the scanned times")
