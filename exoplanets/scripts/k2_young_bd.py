"""K2 transit sensitivity for young brown dwarfs, and a quick box search of their light curves.

    .venv/bin/python scripts/k2_young_bd.py [--out results/k2_young_bd] [--workers 8]

Input: samples/young_bd_k2.csv (scripts/young_bd_targets.py), one row per object and campaign.
For each light curve:
1. Official K2 long-cadence PDCSAP (SAP if PDCSAP is empty), quality == 0, on the regular cadence
   grid (29.4 min, gaps are NaN), normalised.
2. Flares are masked first (0.05 d before to 0.3 d after the peak): a running median dragged up
   by a flare leaves false dips next to it. Variability: young brown dwarfs rotate in 0.2-5 d
   with spot amplitudes of up to several %. If the Lomb-Scargle peak (0.05-15 d) has power
   > 0.05, a 3-harmonic Fourier series (low points clipped) is divided out, fitted in
   overlapping chunks (spots evolve) blended with triangular weights; up to three periods in
   turn (binary companions, differential rotation). Then a running median of 0.51 d is
   divided out; where its window is one-sided (gaps, masked flares) a robust local line
   replaces it. Remaining positive outliers (> 4 sigma) and isolated low points (> 5 sigma,
   no neighbour below 2 sigma) are removed.
   Dilution: the aperture brightness (median SAP flux, Kp = 12 at 1.74e5 e-/s) is compared
   with the brown dwarf's expected Kp (Gaia G + 0.23, or J + (Kp - J)(SpT)); when the aperture
   is > 0.5 mag brighter, a neighbour dominates and the noise is divided by the brown dwarf's
   share of the flux. Unusable: no positive flux, per-cadence scatter > 10 %, or the K2 target
   more than 1" from the brown dwarf.
3. Box depths for durations D = 1, 2, 3, 4.5 h: mean of the box against the mean of flanks of
   the same width on both sides; sigma_box(D) = 1.4826 MAD of all box depths, so red noise is
   included. beta = sigma_box / white-noise expectation.
4. Detrending losses: box dips of known depth injected at random times into the raw light
   curve and passed through steps 2-3 give the recovery factor r(D).
5. Host: Teff from the spectral type (young scale of Luhman et al. 2003, extended to early L),
   mass and radius from the BHAC15 tracks at the age of the region (USco 10 Myr, Oph 1 Myr,
   Tau 2 Myr); below the 0.01 Msun track the host is set to 0.01 Msun (flag).
6. Sensitivity: for a planet on a circular orbit with impact parameter 0.5, T14 = P/pi
   asin(R*/a) sqrt(1 - b^2), N = covered time / P transits, S/N = 0.9 r k^2 / sigma_box sqrt(N)
   (0.9 for limb darkening and ingress/egress); detected at S/N >= 9 with N >= 2 (the 50 % point
   of the stage-7 injections), single transit at S/N >= 10. Gives the smallest detectable
   radius as a function of P, and the transit probability R*/a.
7. Iterated box least squares on the cleaned light curve in two period ranges (1-40 and
   0.2-1 d): period, depth, S/N of each pass; the same on the inverted light curve (bumps) for
   the false-alarm scale of each range.
Writes <out>/per_lc.csv (with R_min against P per light curve) and plots of the best BLS
signals; scripts/k2_young_bd_summary.py does the vetting and the sample statistics.
"""
import argparse
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import matplotlib
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares, LombScargle

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
LC_DIR = ROOT / "data" / "young_bd" / "lc"
CAD = 0.0204340  # d, K2 long cadence
DUR_H = np.array([1.0, 2.0, 3.0, 4.5])
DUR_N = np.round(DUR_H / 24 / CAD).astype(int)  # 2, 4, 6, 9 cadences
# Tried and dropped: boxes of 6.5 and 9 h on a 1.25-d running median (central transits of Tau
# and Oph hosts last 5-9 h at P > 5 d), and limiting each duration to what a transit across
# the host can last. Both raised the false-alarm threshold of the inverted search (EVEREST,
# 1-40 d: 9.8 instead of 8.7 with the limit; 14.7 instead of 10.8 with the long boxes, in a
# test with the limit on), through spot residuals and the variability of two disk objects, and
# gained no sensitivity: a 4.5-h box measures the full depth of a longer transit.
AGE_MYR = {"USco": 10.0, "Oph": 1.0, "Tau": 2.0}
P_GRID = np.round(np.geomspace(0.3, 30, 21), 3)
R_EARTH_RSUN = 0.009168
R_JUP_RSUN = 0.10045
SNR_PERIODIC, SNR_SINGLE = 9.0, 10.0
KP_ZERO, FLUX_ZERO = 12.0, 1.74e5  # Kp = 12 gives 1.74e5 e-/s (Kepler Instrument Handbook)
MAX_SEP, MAX_SCATTER = 1.0, 0.1  # arcsec; per-cadence scatter above 10 %: unusable
NHARM = 3  # harmonics of the spot-modulation model
NPER = 3  # rotation periods prewhitened in turn
# Teff of young late-M (Luhman et al. 2003) and early L dwarfs (approximate)
SPT_TEFF = np.array([[6, 2990], [6.5, 2935], [7, 2880], [7.5, 2795], [8, 2710], [8.5, 2555],
                     [9, 2400], [9.5, 2300], [10, 2200], [11, 2100], [12, 2000], [13, 1900],
                     [15, 1700]])


# ---------------------------------------------------------------- data
EVEREST_DIR = ROOT / "data" / "young_bd" / "everest"
SOURCES = ("pdcsap", "everest")
EVEREST_OUTLIER = 1 << 24  # EVEREST QUALITY bit "outlier" (bit 25, counting from 1)


def lc_path(epic, c, source="pdcsap"):
    if source == "everest":
        return EVEREST_DIR / f"hlsp_everest_k2_llc_{epic}-c{c:02d}_kepler_v2.0_lc.fits"
    return LC_DIR / f"ktwo{epic}-c{c:02d}_llc.fits"


def lc_url(epic, c, source="pdcsap"):
    e = str(epic)
    if source == "everest":  # EVEREST 2.0 (Luger et al. 2018), pixel-level decorrelation
        return (f"https://archive.stsci.edu/hlsps/everest/v2/c{c:02d}/{e[:4]}00000/{e[4:9]}/"
                f"hlsp_everest_k2_llc_{e}-c{c:02d}_kepler_v2.0_lc.fits")
    return (f"https://archive.stsci.edu/missions/k2/lightcurves/c{c}/{e[:4]}00000/{e[4:6]}000/"
            f"ktwo{e}-c{c:02d}_llc.fits")


def download(epic, c, source="pdcsap"):
    p = lc_path(epic, c, source)
    if p.exists() and p.stat().st_size > 0:
        return p
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        with urllib.request.urlopen(lc_url(epic, c, source), timeout=180) as r:
            data = r.read()
    except Exception as exc:  # noqa: BLE001
        print(f"  {epic} c{c} {source}: {exc}")
        return None
    p.write_bytes(data)
    return p


def on_grid(cad, t, flux, ok):
    """Flux on the regular cadence grid (NaN in gaps), normalised; time filled linearly."""
    n = cad.max() - cad.min() + 1
    grid_t = np.full(n, np.nan)
    i = cad - cad.min()
    good_t = np.isfinite(t)
    grid_t[i[good_t]] = t[good_t]
    k = np.arange(n)
    fin = np.isfinite(grid_t)
    grid_t = np.interp(k, k[fin], grid_t[fin])
    f = np.full(n, np.nan)
    f[i[ok]] = flux[ok]
    return grid_t, f / np.nanmedian(f)


def load(epic, c, source="pdcsap"):
    """Normalised flux on the regular cadence grid (NaN in gaps), time in BKJD, the light-curve
    type and the brightness of the official aperture (median SAP flux, as Kp)."""
    with fits.open(lc_path(epic, c, "pdcsap")) as h:
        d = h[1].data
        cad, t, q = d["CADENCENO"], d["TIME"], d["SAP_QUALITY"]
        flux = d["PDCSAP_FLUX"].astype(float)
        src = "PDCSAP"
        if np.isfinite(flux).sum() < 500:
            flux, src = d["SAP_FLUX"].astype(float), "SAP"
        sap = np.nanmedian(d["SAP_FLUX"][q == 0])
    with np.errstate(invalid="ignore", divide="ignore"):
        kp_meas = KP_ZERO - 2.5 * np.log10(sap / FLUX_ZERO)  # brightness in the aperture
    if source == "everest":
        # FCOR: PLD-detrended and CBV-corrected. EVEREST's QUALITY = 0, except that EVEREST's
        # own outlier bit (2^24) is ignored: it flags the in-dip points of any dip deeper than a
        # few per cent (both known dippers lose their dips), so it would remove giant-planet
        # transits. The official SAP_QUALITY instead lets through cadences that EVEREST flags
        # from the target pixel file (2^22) and that carry most of the junk.
        with fits.open(lc_path(epic, c, "everest")) as h:
            d = h[1].data
            cad, t = d["CADN"].astype(int), d["TIME"]
            q = d["QUALITY"].astype(np.int64) & ~np.int64(EVEREST_OUTLIER)
            flux, src = d["FCOR"].astype(float), "EVEREST"
    ok = (q == 0) & np.isfinite(flux) & np.isfinite(t)
    grid_t, f = on_grid(cad, t, flux, ok)
    return grid_t, f, src, kp_meas


def dilution(row, kp_meas):
    """Fraction of the aperture flux that comes from the brown dwarf (1 if no brighter blend).
    Expected Kp of the brown dwarf: G + 0.23, or J + (Kp - J)(SpT), both calibrated on this
    sample's light curves whose aperture brightness matches G within 0.6 mag."""
    if np.isfinite(row.Gmag):
        kp_bd = row.Gmag + 0.23
    elif np.isfinite(row.Jmag):
        kp_bd = row.Jmag + np.interp(row.spt_num, [6, 7, 8, 9, 11], [4.22, 4.33, 4.71, 4.83, 5.0])
    else:
        return np.nan
    if not np.isfinite(kp_meas):
        return 0.0
    dk = kp_bd - kp_meas  # > 0: the aperture is brighter than the brown dwarf
    return float(10 ** (-0.4 * dk)) if dk > 0.5 else 1.0


# ---------------------------------------------------------------- cleaning
def rotation_model(t, f):
    """Model of spot modulation (ones if none): up to NPER periods, each found by Lomb-Scargle
    (0.05-15 d, power >= 0.05) on the light curve divided by the model of the earlier ones and
    fitted in turn (prewhitening: binary companions and differential rotation leave coherent
    modulation at a second period that box searches pick up in both signs). Also returns the
    first period and its power."""
    m = np.isfinite(f)
    if m.sum() < 300:
        return np.ones_like(f), np.nan, 0.0
    freq = np.linspace(1 / 15, 1 / 0.05, 20000)
    model, first, fitted = np.ones_like(f), None, []
    for _ in range(NPER):
        g = f / model
        # periodogram without gross outliers (> 10 robust sigma), which flatten it
        x = g[m] - np.median(g[m])
        ok = np.abs(x) < 10 * 1.4826 * np.median(np.abs(x))
        pw = LombScargle(t[m][ok], g[m][ok]).power(freq)
        j = np.argmax(pw)
        P, power = 1 / freq[j], pw[j]
        first = first or (P, power)
        if power < 0.05:
            break
        # a harmonic of a fitted period is its non-sinusoidal shape, not a new period
        if any(abs(P * n / q - 1) < 0.01 or abs(q * n / P - 1) < 0.01
               for q in fitted for n in range(1, 7)):
            break
        model = model * _periodic_fit(t, g, m, P)
        fitted.append(P)
    return model, *first


def _periodic_fit(t, f, m, P):
    """Smooth periodic model of f at period P, slowly evolving."""
    # A smooth Fourier series (NHARM harmonics) and not a binned phase curve: a binned median
    # with ~1-h bins reproduces a transit whose period the periodogram picked up and erases it.
    # Points more than 3 sigma below the fit are dropped and the fit repeated (dips protected).
    # Overlapping chunks: fits centred every `chunk` days, each weighted by a triangle of
    # half-width `chunk` (in the fit and in the blend), so that the model has no steps where
    # chunks meet (separate 10-d chunks left steps above 3 sigma in a third of the light
    # curves, up to 20 %, which the running median turned into dips and steps). Half-width
    # max(5 d, 1.5 P): wider triangles follow fast-evolving spots of disk objects less well.
    chunk = max(5.0, 1.5 * P)
    centres = np.arange(t[0], t[-1] + chunk, chunk)

    def design(x):
        cols = [np.ones_like(x)]
        for h in range(1, NHARM + 1):
            cols += [np.sin(2 * np.pi * h * x / P), np.cos(2 * np.pi * h * x / P)]
        return np.array(cols).T

    def fit(sm, wt):
        use = sm.copy()
        for _ in range(3):
            sw = np.sqrt(wt[use])
            coef, *_ = np.linalg.lstsq(D[use] * sw[:, None], f[use] * sw, rcond=None)
            res = f - D @ coef
            sd = 1.4826 * np.nanmedian(np.abs(res[sm]))
            use = sm & (res > -3 * sd)
        return D @ coef

    D = design(t)
    acc, wsum = np.zeros_like(f), np.zeros_like(f)
    for c in centres:
        wt = np.clip(1 - np.abs(t - c) / chunk, 0, None)
        sm = (wt > 0) & m
        if sm.sum() < 50:
            continue
        acc += wt * fit(sm, wt)
        wsum += wt
    if not (wsum > 0).any():  # too little data in every chunk: one fit to the whole curve
        return fit(m, np.ones_like(f))
    ok = wsum > 0
    return np.interp(t, t[ok], acc[ok] / wsum[ok])  # cadences no chunk reaches: nearest


def running_median(f, w):
    return pd.Series(f).rolling(w, center=True, min_periods=w // 3).median().to_numpy()


def mask_flares(t, f):
    """Mask flares before any smoothing: a flare (several sigma above a 0.5-d running median,
    >= 2 cadences or one > 10 sigma) is removed from 0.05 d before to 0.3 d after its peak,
    because the median it drags up leaves false dips around it."""
    g = f.copy()
    for _ in range(2):
        base = running_median(g, 25)
        x = g / base - 1
        s = 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))
        hi = np.nan_to_num(x, nan=0.0) > 4 * s
        pair = hi & (np.roll(hi, 1) | np.roll(hi, -1))
        big = np.nan_to_num(x, nan=0.0) > 10 * s
        for i in np.where(pair | big)[0]:
            g[(t > t[i] - 0.05) & (t < t[i] + 0.3)] = np.nan
    return g


def local_linear(y, w, n_iter=4, c=5.0):
    """Robust local straight-line trend: in a window of w cadences around each cadence, a line
    fitted with Tukey biweights (c * the light curve's robust scatter of the residuals). Unlike
    a running median it is not biased where the window is one-sided (data gaps after masked
    flares, ends of the light curve) and the light curve has a slope there."""
    h = w // 2
    yp = np.concatenate([np.full(h, np.nan), y, np.full(h, np.nan)])
    Y = np.lib.stride_tricks.sliding_window_view(yp, w)
    X = np.arange(w) - h
    v = np.isfinite(Y)
    Yz = np.where(v, Y, 0.0)
    with np.errstate(invalid="ignore", divide="ignore", all="ignore"):
        level = np.nanmedian(np.where(v, Y, np.nan), axis=1)
        slope = np.zeros(len(y))
        wt = v.astype(float)  # start: ordinary least squares (flares are already masked)
        for it in range(n_iter + 1):
            if it:
                res = np.where(v, Y - level[:, None] - slope[:, None] * X, np.nan)
                s = 1.4826 * np.nanmedian(np.abs(res[:, h][np.isfinite(res[:, h])]))
                u = res / (c * s)
                wt = np.where(v & (np.abs(u) < 1), (1 - u ** 2) ** 2, 0.0)
            S0, S1, S2 = wt.sum(1), (wt * X).sum(1), (wt * X ** 2).sum(1)
            T0, T1 = (wt * Yz).sum(1), (wt * X * Yz).sum(1)
            det = S0 * S2 - S1 ** 2
            ok = det > 1e-9 * np.maximum(S0, 1) ** 2
            level = np.where(ok, (S2 * T0 - S1 * T1) / det, level)
            slope = np.where(ok, (S0 * T1 - S1 * T0) / det, 0.0)
    level[v.sum(1) < w // 3] = np.nan
    return level


def trend(y, w):
    """Running median of w cadences where the window has data on both sides (>= w/6 valid
    cadences on each), the robust local line where it is one-sided: after a flare mask or a
    gap the median of the data on one side is biased by the slope of the light curve and
    leaves false dips at the edge (EPIC 205137295)."""
    h = w // 2
    cs = np.concatenate([[0], np.cumsum(np.isfinite(y))])
    i = np.arange(len(y))
    left = cs[i] - cs[np.clip(i - h, 0, None)]
    right = cs[np.clip(i + h + 1, None, len(y))] - cs[i + 1]
    out = running_median(y, w)
    one = np.minimum(left, right) < h / 3
    if one.any():
        out[one] = local_linear(y, w)[one]
    return out


def clean(t, f):
    f = mask_flares(t, f)
    rot, P, power = rotation_model(t, f)
    r = f / rot
    r = r / trend(r, 25) - 1  # 0.51 d
    s = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    r[r > 4 * s] = np.nan  # flares
    r[np.abs(r) > 0.6] = np.nan  # no transit is deeper than 60 %
    # isolated low points (cosmic rays, pointing glitches): > 5 sigma below, and neither
    # neighbour below 2 sigma and at least a quarter of the point's depth. A transit of >= 1 h
    # covers >= 2 cadences, and for most phasings the shallower of them is >= 25 % of the
    # deeper; the few shortest transits lost in the worst phasing show up in the injections.
    # A masked neighbour is replaced by the nearest valid cadence within 3 (masks punch holes
    # into real eclipses, as in the control binaries of k2_young_bd_control.py).
    x = np.nan_to_num(r, nan=0.0)
    lo = x < -5 * s

    def nearest(step):
        nb = np.full(len(r), np.nan)
        for j in (3, 2, 1):  # the nearest valid one wins
            sh = np.roll(r, step * j)
            nb = np.where(np.isfinite(sh), sh, nb)
        return np.nan_to_num(nb, nan=0.0)
    nb = np.minimum(nearest(1), nearest(-1))
    deep_nb = (nb < -2 * s) & (nb < 0.25 * x)
    r[lo & ~deep_nb] = np.nan
    return r, P, power


def box_depths(r, n):
    """Depth of a box of n cadences against flanks of n on both sides, at every cadence."""
    v = np.isfinite(r)
    x = np.where(v, r, 0.0)
    cs = np.concatenate([[0.0], np.cumsum(x)])
    cn = np.concatenate([[0], np.cumsum(v)])
    N = len(r)
    i = np.arange(N)
    a, b = i - n // 2, i - n // 2 + n  # box [a, b)
    out = np.full(N, np.nan)
    ok = (a - n >= 0) & (b + n <= N)
    a, b, ii = a[ok], b[ok], i[ok]

    def mean(lo, hi):
        cnt = cn[hi] - cn[lo]
        with np.errstate(invalid="ignore", divide="ignore"):
            return (cs[hi] - cs[lo]) / cnt, cnt
    mb, nb = mean(a, b)
    ml, nl = mean(a - n, a)
    mr, nr = mean(b, b + n)
    good = (nb >= 0.7 * n) & (nl >= 0.5 * n) & (nr >= 0.5 * n)
    out[ii[good]] = ((ml + mr) / 2 - mb)[good]
    return out


def noise(r):
    s_pt = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    res = []
    for n in DUR_N:
        d = box_depths(r, n)
        sb = 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d)))
        res.append((sb, sb / (s_pt * np.sqrt(1 / n + 1 / (2 * n)))))
    return s_pt, res


def recovery(t, f, sigma_box, rng):
    """Recovery factor of box dips through clean() for each duration."""
    out = []
    fin = np.where(np.isfinite(f))[0]
    for n, sb in zip(DUR_N, sigma_box):
        depth = max(8 * sb, 2e-4)
        g = f.copy()
        centres = []
        for c in rng.choice(fin, 60, replace=False):
            if all(abs(c - c0) > 10 * n for c0 in centres) and 2 * n < c < len(f) - 2 * n:
                centres.append(c)
            if len(centres) == 20:
                break
        for c in centres:
            g[c - n // 2: c - n // 2 + n] -= depth
        r, _, _ = clean(t, g)
        d = box_depths(r, n)
        meas = np.array([d[c] for c in centres])
        out.append(np.nanmedian(meas) / depth)
    return np.array(out)


# ---------------------------------------------------------------- host
def bhac15():
    rows = []
    for line in (ROOT / "data" / "young_bd" / "BHAC15_tracks.txt").read_text().splitlines():
        p = line.split()
        if len(p) == 13 and not line.startswith("!"):
            try:
                rows.append([float(x) for x in p[:6]])
            except ValueError:
                pass
    return pd.DataFrame(rows, columns=["m", "logt", "teff", "logl", "logg", "r"])


def iso(tracks, age_myr):
    """Teff, R, logL against mass at one age."""
    lt = np.log10(age_myr * 1e6)
    out = []
    for m, g in tracks.groupby("m"):
        if g.logt.min() <= lt <= g.logt.max():
            out.append([m, np.interp(lt, g.logt, g.teff), np.interp(lt, g.logt, g.r),
                        np.interp(lt, g.logt, g.logl)])
    return pd.DataFrame(out, columns=["m", "teff", "r", "logl"]).sort_values("m")


def host(spt_num, region, isos):
    teff = np.interp(spt_num, SPT_TEFF[:, 0], SPT_TEFF[:, 1])
    i = isos[region]
    if teff < i.teff.min():
        return teff, i.m.iloc[0], i.r.iloc[0], i.logl.iloc[0], "below_grid"
    m = np.interp(teff, i.teff, i.m)
    return teff, m, np.interp(m, i.m, i.r), np.interp(m, i.m, i.logl), ""


def a_rsun(m_sun, p_d):
    return 215.032 * (m_sun * (p_d / 365.25) ** 2) ** (1 / 3)


def rmin(row, sig, rec, covered_d):
    """Smallest detectable planet radius (R_Earth) per period; periodic and single transit."""
    out = {}
    for P in P_GRID:
        a = a_rsun(row.m, P)
        T14_h = P / np.pi * np.arcsin(min(1.0, row.r / a)) * np.sqrt(1 - 0.25) * 24
        ls = np.interp(np.log(T14_h), np.log(DUR_H), np.log(sig))
        rr = np.interp(np.log(T14_h), np.log(DUR_H), rec)
        s = np.exp(ls) * np.sqrt(np.clip(T14_h, 1, None) / T14_h)  # durations < 1 h: 1-h box
        N = covered_d / P
        k2_p = SNR_PERIODIC * s / (0.9 * rr * np.sqrt(N)) if N >= 2 else np.inf
        k2_s = SNR_SINGLE * s / (0.9 * rr)
        out[f"rp_{P}"] = np.sqrt(k2_p) * row.r / R_EARTH_RSUN
        out[f"rs_{P}"] = np.sqrt(k2_s) * row.r / R_EARTH_RSUN
        out[f"ptr_{P}"] = min(1.0, row.r / a)
        out[f"t14_{P}"] = T14_h
    return out


# ---------------------------------------------------------------- BLS
# two period ranges searched separately, each with its own false-alarm threshold: at P < 1 d
# residual spot modulation of fast rotators gives box signals of both signs far above the noise
# of the 1-40 d range, where the limits are computed. Prefix of the output columns: "" for
# 1-40 d (bls*, inv*), "s" for 0.2-1 d (sbls*, sinv*).
BLS_RANGES = {"": (1.0, 40.0), "s": (0.2, 1.0)}
BLS_NP_PER_E = 6600  # log-period grid points per e-fold
BLS_NITER = 3  # passes; each masks the previous best signal
EDGE_D = 0.5  # d trimmed at both ends of the light curve (ramps and end-of-campaign steps)
Q_MAX = 0.2  # largest duration / period searched: a central transit across these hosts lasts
# ~0.2 P at P = 0.2 d and less at longer P; longer boxes only fit residual spot or systematics
# sinusoids
MASK_MAX = 0.1  # stop the passes if masking a signal would remove more of the remaining data:
# the comb left behind gives spurious signals at nearly the same period


def _bls_best(tm, xm, periods):
    """Best (P, t0, dur, depth) of an astropy BLS with S/N objective, each duration searched
    only at periods >= dur / Q_MAX."""
    model, best = BoxLeastSquares(tm, xm), None
    for d in DUR_H / 24:
        pp = periods[periods >= d / Q_MAX]
        if len(pp) == 0:
            continue
        res = model.power(pp, d, objective="snr")
        j = np.argmax(res.power)
        if best is None or res.power[j] > best[0]:
            best = (res.power[j], res.period[j], res.transit_time[j], d, res.depth[j])
    return best[1:]


def bls_passes(t, r, sig, sign=1, n_iter=BLS_NITER, prange=BLS_RANGES[""]):
    """Iterated box least squares: yields the best signal of each pass (dict with p, t0, dur_h,
    depth, ntr, snr), masking +-1 duration around its transits before the next pass. The
    first and last EDGE_D days are not searched. Periods in prange, durations up to Q_MAX * P; a
    signal must have >= 1 transit with data (N = 1 is a single event); the passes stop when a
    mask would remove more than MASK_MAX of the data. S/N = depth / sigma_box(dur) * sqrt(N)."""
    x = np.where(np.isfinite(r), sign * r, np.nan)
    fin = t[np.isfinite(x)]
    if len(fin) == 0:
        return
    x[(t < fin.min() + EDGE_D) | (t > fin.max() - EDGE_D)] = np.nan
    lo, hi = prange
    periods = np.exp(np.linspace(np.log(lo), np.log(hi), int(BLS_NP_PER_E * np.log(hi / lo))))
    for _ in range(n_iter):
        m = np.isfinite(x)
        if m.sum() < 200:
            return
        P, t0, dur, dep = _bls_best(t[m], x[m], periods)
        ph = np.abs(((t[m] - t0 + P / 2) % P) - P / 2)
        n_tr = len(np.unique(np.round((t[m][ph < dur / 2] - t0) / P)))
        s_ = np.exp(np.interp(np.log(dur * 24), np.log(DUR_H), np.log(sig)))
        yield dict(p=P, t0=t0, dur_h=dur * 24, depth=dep, ntr=n_tr,
                   snr=dep / s_ * np.sqrt(max(n_tr, 1)))
        cut = np.abs(((t - t0 + P / 2) % P) - P / 2) < dur
        if (cut & m).sum() > MASK_MAX * m.sum():
            return
        x[cut] = np.nan


def bls(t, r, sig, n_iter=BLS_NITER):
    """Iterated BLS in each period range on the light curve ({pre}bls{i}_*, i = 1..n_iter) and
    on its inverted copy (bumps; the scale of false alarms from this light curve's own noise).
    {pre}bls_* and {pre}inv_* are the pass with the highest S/N."""
    out = {}
    for pre, prange in BLS_RANGES.items():
        for sign, tag in [(1, pre + "bls"), (-1, pre + "inv")]:
            passes = list(bls_passes(t, r, sig, sign, n_iter, prange))
            for i, ps in enumerate(passes, 1):
                if sign > 0:
                    out.update({f"{tag}{i}_{k_}": v for k_, v in ps.items()})
            best = max(passes, key=lambda x: x["snr"]) if passes else \
                dict(p=np.nan, t0=np.nan, dur_h=np.nan, depth=np.nan, ntr=0, snr=0.0)
            out.update({f"{tag}_{k_}": v for k_, v in best.items()})
    return out


def plot_bls(t, f, r, row, out):
    P, t0, dur = row.bls_p, row.bls_t0, row.bls_dur_h / 24
    fig, ax = plt.subplots(3, 1, figsize=(9, 8))
    ax[0].plot(t, f, ",k")
    ax[0].set_title(f"EPIC {row.epic} c{row.campaign} {row.twomass} {row.spt} ({row.region})"
                    f"  Prot={row.prot:.2f} d")
    ax[1].plot(t, r, ",k")
    for k in np.arange(np.floor((t[0] - t0) / P), np.ceil((t[-1] - t0) / P) + 1):
        ax[1].axvline(t0 + k * P, color="r", alpha=0.2)
    ph = ((t - t0 + P / 2) % P - P / 2) * 24
    ax[2].plot(ph, r, ".k", ms=2)
    ax[2].set_xlim(-5 * row.bls_dur_h, 5 * row.bls_dur_h)
    ax[2].set_title(f"P={P:.4f} d  depth={row.bls_depth * 1e3:.2f} ppt  dur={row.bls_dur_h:.1f} h"
                    f"  N={row.bls_ntr}  S/N={row.bls_snr:.1f}")
    ax[2].set_xlabel("hours from mid-transit")
    fig.tight_layout()
    fig.savefig(out, dpi=90)
    plt.close(fig)


# ---------------------------------------------------------------- main
def process(args):
    row, isos, seed, source = args
    row = SimpleNamespace(**row)
    if not (lc_path(row.epic, row.campaign).exists()
            and lc_path(row.epic, row.campaign, source).exists()):
        return None, None
    t, f, src, kp_meas = load(row.epic, row.campaign, source)
    if np.isfinite(f).sum() < 500:
        return None, None
    r, prot, power = clean(t, f)
    s_pt, nz = noise(r)
    sig = np.array([x[0] for x in nz])
    rec = recovery(t, f, sig, np.random.default_rng(seed))
    covered = np.isfinite(r).sum() * CAD
    dil = dilution(row, kp_meas)
    usable = bool(np.isfinite(kp_meas) and s_pt < MAX_SCATTER and row.sep_arcsec < MAX_SEP
                  and dil > 0)
    d_eff = dil if np.isfinite(dil) else 1.0
    teff, m, rad, logl, flag = host(row.spt_num, row.region, isos)
    h = SimpleNamespace(m=m, r=rad)
    res = dict(vars(row))
    res.update(src=src, kp_meas=kp_meas, dilution=dil, usable=usable,
               n_good=int(np.isfinite(r).sum()), covered_d=covered, prot=prot,
               rot_power=power, rot_amp=np.nanpercentile(f, 95) - np.nanpercentile(f, 5),
               s_pt_ppm=s_pt * 1e6, teff=teff, m_sun=m, r_sun=rad, logl=logl, host_flag=flag)
    for h_, (sb, beta), rr in zip(DUR_H, nz, rec):
        res[f"sig{h_:g}h_ppm"] = sb * 1e6
        res[f"beta{h_:g}h"] = beta
        res[f"rec{h_:g}h"] = rr
    if d_eff > 0:
        res.update(rmin(h, sig / d_eff, rec, covered))  # noise of the brown dwarf's own flux
    res.update(bls(t, r, sig))
    return res, (t, f, r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/k2_young_bd")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--plots", type=int, default=25, help="plot the N highest BLS S/N")
    ap.add_argument("--source", choices=SOURCES, default="pdcsap",
                    help="official PDCSAP or EVEREST 2.0 light curves")
    args = ap.parse_args()
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    LC_DIR.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(ROOT / "samples" / "young_bd_k2.csv", dtype={"epic": str})
    s = s.drop_duplicates(["epic", "campaign"]).reset_index(drop=True)
    with ThreadPoolExecutor(args.workers) as ex:
        paths = list(ex.map(lambda x: download(*x), zip(s.epic, s.campaign)))
        if args.source != "pdcsap":
            paths = list(ex.map(lambda x: download(*x, args.source), zip(s.epic, s.campaign)))
    print(f"downloaded {sum(p is not None for p in paths)} of {len(s)}")
    tracks = bhac15()
    isos = {k: iso(tracks, v) for k, v in AGE_MYR.items()}
    rows, curves = [], {}
    jobs = [(row, isos, i, args.source) for i, row in enumerate(s.to_dict("records"))]
    with ProcessPoolExecutor(args.workers) as ex:
        for (row, _, _, _), (res, c) in zip(jobs, ex.map(process, jobs)):
            if res is None:
                print(f"  {row['epic']} c{row['campaign']}: no usable light curve")
                continue
            rows.append(res)
            curves[(row["epic"], row["campaign"])] = c
    d = pd.DataFrame(rows)
    d.to_csv(out / "per_lc.csv", index=False)
    top = d[d.usable].sort_values("bls_snr", ascending=False).head(args.plots)
    (out / "bls").mkdir(exist_ok=True)
    for row in top.itertuples(index=False):
        t, f, r = curves[(row.epic, row.campaign)]
        plot_bls(t, f, r, row, out / "bls" / f"{row.epic}_c{row.campaign}.png")
    print(f"{len(d)} light curves; written {out / 'per_lc.csv'}")


if __name__ == "__main__":
    main()
