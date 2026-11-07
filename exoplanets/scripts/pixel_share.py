"""Single-pixel test for a dip: does the brightest aperture pixel lose the same fraction of
its flux as all the other aperture pixels together?

    .venv/bin/python scripts/pixel_share.py <kic> <tc_bkjd> <duration_h> [<kic> <tc> <dur> ...]
    .venv/bin/python scripts/pixel_share.py --events <events.csv> --out <result.csv> [--workers 4]

A dip on the target (or on any point source near the middle of the aperture) dims every
pixel by roughly the same fraction, because the Kepler PSF spreads a star over several
pixels (the brightest one holds 25-60% of the light). A cosmic-ray hit that lowers the
sensitivity of one pixel for a few hours (SPSD) puts the whole dip into that pixel; a
neighbour star at the aperture edge puts it into the outer pixels.
Target pixel file from the MAST archive (cached in data/tpf; the quarter is taken from the
cached light curve, so only one file is fetched); quadratic baseline from data more than
0.1 d outside the dip in a +-0.6 or +-1 d window (whichever is less noisy); the depth is the mean over the central half of
the dip. ratio = (depth of the other pixels) / (depth of the brightest pixel), about 1 on
the target.
Verdict, in this order:
- "not_in_pixels": the depth in the summed aperture pixels is below 0.3 of the depth measured
  the same way (same cadences, window and baseline) in the PDC light curve, and 3 sigma
  short of it: the dip comes from the PDC processing, not from the pixels;
- "one_pixel": the ratio is below 0.5 and the two depths differ by > 3 sigma;
- "outer_pixels": the ratio is above 2 (or negative) and they differ by > 3 sigma;
- "uniform": both depths > 3 sigma and the ratio 0.5-2 (on the target);
- "weak": anything else (too shallow to tell).
The events file needs the columns kic, tc, duration_h (others are carried over).
"""
import argparse
import re
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data" / "tpf"
URL = "https://archive.stsci.edu/missions/kepler/target_pixel_files/{d4}/{kic9}/"
# long-cadence TPF file stamps, one per quarter (the same for every target)
STAMP = {0: "2009131105131", 1: "2009166043257", 2: "2009259160929", 3: "2009350155506", 4: "2010078095331",
         5: "2010174085026", 6: "2010265121752", 7: "2010355172524", 8: "2011073133259", 9: "2011177032512",
         10: "2011271113734", 11: "2012004120508", 12: "2012088054726", 13: "2012179063303", 14: "2012277125453",
         15: "2013011073258", 16: "2013098041711", 17: "2013131215648"}


def _covers(p, tc):
    t = fits.getdata(p, 1)["TIME"]
    return np.nanmin(t) <= tc <= np.nanmax(t)


def _get(url, p):
    r = requests.get(url, timeout=300)
    if r.status_code != 200:
        return False
    tmp = p.with_suffix(".part")
    tmp.write_bytes(r.content)
    tmp.rename(p)
    return True


def tpf_for(kic, tc):
    kic9 = f"{kic:09d}"
    CACHE.mkdir(parents=True, exist_ok=True)
    for p in sorted(CACHE.glob(f"kplr{kic9}-*_lpd-targ.fits.gz")):
        if _covers(p, tc):
            return p
    url = URL.format(d4=kic9[:4], kic9=kic9)
    lc = ROOT / "data" / "lc" / f"kic{kic}_long.npz"
    if lc.exists():                                          # the quarter from the cached light curve
        d = np.load(lc)
        k = np.argmin(np.abs(d["time"] - tc))
        name = f"kplr{kic9}-{STAMP[int(d['quarter'][k])]}_lpd-targ.fits.gz"
        p = CACHE / name
        if (p.exists() or _get(url + name, p)) and _covers(p, tc):
            return p
    for n in sorted(set(re.findall(rf'href="(kplr{kic9}-\d+_lpd-targ.fits.gz)"', requests.get(url, timeout=60).text))):
        p = CACHE / n
        if p.exists() or not _get(url + n, p):
            continue
        if _covers(p, tc):
            return p
    return None


def share(kic, tc, dur_h, window=1.0):
    with fits.open(tpf_for(kic, tc)) as h:
        d = h[1].data
        ap = (h[2].data & 2) > 0
        t, f, q = d["TIME"], d["FLUX"].astype(float), d["QUALITY"]
    dur = dur_h / 24
    good = np.isfinite(t) & np.all(np.isfinite(f[:, ap]), axis=1)
    near = good & (np.abs(t - tc) < dur / 2 + window)
    t, f, q = t[near], f[near], q[near]
    inn = np.abs(t - tc) < dur / 4
    oot = np.abs(t - tc) > dur / 2 + 0.1
    if inn.sum() < 2 or oot.sum() < 20:
        raise ValueError("too few cadences")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.where(ap, np.nanmean(f[oot], axis=0), -1)
    i, j = np.unravel_index(np.argmax(mean), mean.shape)
    bright = f[:, i, j]
    rest = np.nansum(np.where(ap, f, 0), axis=(1, 2)) - bright

    def depth(y):
        c = np.polyfit(t[oot] - tc, y[oot], 2)
        r = y / np.polyval(c, t - tc) - 1
        return -r[inn].mean(), np.std(r[oot]) / np.sqrt(inn.sum())
    (db, eb), (dr, er) = depth(bright), depth(rest)
    dp = ep = np.nan                                         # the same estimator on the PDC light curve
    lc = ROOT / "data" / "lc" / f"kic{kic}_long.npz"
    if lc.exists():
        z = np.load(lc)
        m = np.isin(np.round(z["time"], 4), np.round(t, 4))
        if m.sum() > 0.9 * len(t):
            tt, ff = z["time"][m], z["flux"][m]
            i2, o2 = np.abs(tt - tc) < dur / 4, np.abs(tt - tc) > dur / 2 + 0.1
            c = np.polyfit(tt[o2] - tc, ff[o2], 2)
            rr = ff / np.polyval(c, tt - tc) - 1
            dp, ep = -rr[i2].mean(), np.std(rr[o2]) / np.sqrt(i2.sum())
    flags = sorted(set(int(x) for x in q[np.abs(t - tc) < dur / 2 + 0.05] if x))
    return dict(bright_share=float(bright[oot].mean() / (bright[oot].mean() + rest[oot].mean())),
                depth_bright_ppm=db * 1e6, err_bright=eb * 1e6, depth_rest_ppm=dr * 1e6, err_rest=er * 1e6,
                depth_pdc_ppm=dp * 1e6, err_pdc=ep * 1e6, flags=" ".join(map(str, flags)))


def verdict(r):
    """Adds diff_sigma, ratio, depth_pixels_ppm and the verdict to a share() result."""
    db, eb, dr, er, sh = r["depth_bright_ppm"], r["err_bright"], r["depth_rest_ppm"], r["err_rest"], r["bright_share"]
    diff = (db - dr) / np.hypot(eb, er)
    ratio = dr / db if db != 0 else np.nan
    tot, etot = sh * db + (1 - sh) * dr, np.hypot(sh * eb, (1 - sh) * er)
    dp, ep = r["depth_pdc_ppm"], r["err_pdc"]
    if dp > 3 * ep and tot < 0.3 * dp and dp - tot > 3 * np.hypot(etot, ep):
        v = "not_in_pixels"
    elif diff > 3 and ratio < 0.5:
        v = "one_pixel"
    elif diff < -3 and (ratio > 2 or ratio < 0):
        v = "outer_pixels"
    elif db > 3 * eb and dr > 3 * er and 0.5 <= ratio <= 2:
        v = "uniform"
    else:
        v = "weak"
    return {**r, "depth_pixels_ppm": tot, "err_pixels": etot, "diff_sigma": diff, "ratio": ratio, "verdict": v}


def best_share(kic, tc, dur_h):
    """share() with baseline windows of +-0.6 and +-1 d; the one with the smaller errors is kept."""
    res = []
    for w in (0.6, 1.0):
        try:
            res.append({**share(kic, tc, dur_h, w), "window_d": w})
        except ValueError:
            pass
    if not res:
        raise ValueError("too few cadences")
    return min(res, key=lambda r: np.hypot(r["err_bright"], r["err_rest"]))


def cached(kic, tc):
    """True when the target pixel file covering tc is already in data/tpf."""
    return any(_covers(p, tc) for p in CACHE.glob(f"kplr{kic:09d}-*_lpd-targ.fits.gz"))


def _row(x):
    try:
        r = best_share(int(x["kic"]), float(x["tc"]), float(x["duration_h"]))
        return {**x, **verdict(r)}
    except Exception as err:                                  # noqa: BLE001
        return {**x, "verdict": "error", "error": str(err)[:200]}


def select(samples, veto, min_snr):
    """ok events of the stage-3 runs, outside the veto intervals and Q0, with S/N >= min_snr."""
    v = pd.read_csv(veto)
    fr = []
    for s in samples:
        for f in sorted((ROOT / "results" / "single_events" / s).glob("KIC*/events.csv")):
            try:
                d = pd.read_csv(f)
            except pd.errors.EmptyDataError:
                continue
            fr.append(d[d.flag == "ok"].assign(sample=s, kic=int(f.parent.name[3:])))
    e = pd.concat(fr)
    vetoed = np.zeros(len(e), bool)
    for lo, hi in zip(v.start, v.end):
        vetoed |= (e.tc.values >= lo) & (e.tc.values < hi)
    e = e[~vetoed & (e.tc > 131.5) & (e.snr >= min_snr)]
    return e[["sample", "kic", "tc", "duration_h", "depth_ppm", "snr"]].sort_values("snr", ascending=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("args", nargs="*")
    ap.add_argument("--events", help="csv with kic, tc, duration_h")
    ap.add_argument("--samples", nargs="+", help="instead of --events: ok events of these stage-3 runs")
    ap.add_argument("--veto", default=str(ROOT / "results" / "single_events" / "nokoi_quiet2" / "veto_combined.csv"))
    ap.add_argument("--min-snr", type=float, default=10)
    ap.add_argument("--out")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    if a.events or a.samples:
        ev = pd.read_csv(a.events) if a.events else select(a.samples, a.veto, a.min_snr)
        print(f"{len(ev)} events of {ev.kic.nunique()} stars", flush=True)
        rows = ev.to_dict("records")
        with ThreadPoolExecutor(a.workers) as ex:
            res = list(ex.map(_row, rows))
        out = pd.DataFrame(res)
        out.to_csv(a.out, index=False, float_format="%.7g")
        print(out.verdict.value_counts().to_string())
        return
    for k in range(0, len(a.args), 3):
        r = verdict(best_share(int(a.args[k]), float(a.args[k + 1]), float(a.args[k + 2])))
        print(f"KIC {a.args[k]} at {a.args[k + 1]}: brightest pixel ({r['bright_share']:.0%} of the light) "
              f"{r['depth_bright_ppm']:.0f} +- {r['err_bright']:.0f} ppm, other pixels {r['depth_rest_ppm']:.0f} +- "
              f"{r['err_rest']:.0f} ppm; ratio {r['ratio']:.2f}, difference {r['diff_sigma']:.1f} sigma -> {r['verdict']}; "
              f"flags in dip [{r['flags']}]")


if __name__ == "__main__":
    sys.exit(main())
