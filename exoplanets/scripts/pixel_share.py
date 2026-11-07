"""Single-pixel test for a dip: does the brightest aperture pixel lose the same fraction of
its flux as all the other aperture pixels together?

    .venv/bin/python scripts/pixel_share.py <kic> <tc_bkjd> <duration_h> [<kic> <tc> <dur> ...]

A dip on the target (or on any point source) dims every pixel by roughly the same fraction,
because the Kepler PSF spreads a star over several pixels (the brightest one holds about
half the light). A cosmic-ray hit that lowers the sensitivity of one pixel for a few hours
(SPSD) puts the whole dip into that pixel. Target pixel file from the MAST archive (cached
in data/tpf); quadratic baseline from data more than 0.1 d outside the dip, +-1 d window.
Prints the relative depth (ppm) of the brightest pixel and of the rest, the difference in
sigma, and the quality flags inside the dip.
"""
import re
import sys
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data" / "tpf"
URL = "https://archive.stsci.edu/missions/kepler/target_pixel_files/{d4}/{kic9}/"


def tpf_for(kic, tc):
    kic9 = f"{kic:09d}"
    CACHE.mkdir(parents=True, exist_ok=True)
    for p in sorted(CACHE.glob(f"kplr{kic9}-*_lpd-targ.fits.gz")):
        t = fits.getdata(p, 1)["TIME"]
        if np.nanmin(t) <= tc <= np.nanmax(t):
            return p
    url = URL.format(d4=kic9[:4], kic9=kic9)
    for n in sorted(set(re.findall(rf'href="(kplr{kic9}-\d+_lpd-targ.fits.gz)"', requests.get(url, timeout=60).text))):
        p = CACHE / n
        if p.exists():
            continue
        p.write_bytes(requests.get(url + n, timeout=300).content)
        t = fits.getdata(p, 1)["TIME"]
        if np.nanmin(t) <= tc <= np.nanmax(t):
            return p
    return None


def share(kic, tc, dur_h):
    with fits.open(tpf_for(kic, tc)) as h:
        d = h[1].data
        ap = (h[2].data & 2) > 0
        t, f, q = d["TIME"], d["FLUX"].astype(float), d["QUALITY"]
    dur = dur_h / 24
    good = np.isfinite(t) & np.all(np.isfinite(f[:, ap]), axis=1) & (q & 1 == 0)
    near = good & (np.abs(t - tc) < dur / 2 + 1.0)
    t, f, q = t[near], f[near], q[near]
    inn = np.abs(t - tc) < dur / 4
    oot = np.abs(t - tc) > dur / 2 + 0.1
    mean = np.where(ap, np.nanmean(f[oot], axis=0), -1)
    i, j = np.unravel_index(np.argmax(mean), mean.shape)
    bright = f[:, i, j]
    rest = np.nansum(np.where(ap, f, 0), axis=(1, 2)) - bright

    def depth(y):
        c = np.polyfit(t[oot] - tc, y[oot], 2)
        r = y / np.polyval(c, t - tc) - 1
        return -r[inn].mean(), np.std(r[oot]) / np.sqrt(inn.sum())
    (db, eb), (dr, er) = depth(bright), depth(rest)
    flags = sorted(set(int(x) for x in q[np.abs(t - tc) < dur / 2 + 0.05] if x))
    return dict(kic=kic, tc=tc, bright_share=float(bright[oot].mean() / (bright[oot].mean() + rest[oot].mean())),
                depth_bright_ppm=db * 1e6, err_bright=eb * 1e6, depth_rest_ppm=dr * 1e6, err_rest=er * 1e6,
                diff_sigma=(db - dr) / np.hypot(eb, er), ratio_rest_to_bright=dr / db, flags=flags)


if __name__ == "__main__":
    a = sys.argv[1:]
    for k in range(0, len(a), 3):
        r = share(int(a[k]), float(a[k + 1]), float(a[k + 2]))
        print(f"KIC {r['kic']} at {r['tc']}: brightest pixel ({r['bright_share']:.0%} of the light) {r['depth_bright_ppm']:.0f} +- "
              f"{r['err_bright']:.0f} ppm, other pixels {r['depth_rest_ppm']:.0f} +- {r['err_rest']:.0f} ppm; "
              f"rest/bright {r['ratio_rest_to_bright']:.2f}, difference {r['diff_sigma']:.1f} sigma; flags in dip {r['flags']}")
