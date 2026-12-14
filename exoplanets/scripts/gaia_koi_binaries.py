"""Kepler light-curve checks of KOIs whose Gaia DR4 orbit has the transit period (stellar companions).

    .venv/bin/python scripts/gaia_koi_binaries.py

For each KOI: Kepler long-cadence PDCSAP, quarters normalised; transits masked for the phase curve.
1. Transit shape: phase-folded, binned profile; box depth; ratio of the depth in the inner and outer half of the
   transit (a V shape gives a ratio well above 1); odd/even depths.
2. Secondary eclipse at the phase expected from the Gaia e and omega (SB1: omega of the primary; the secondary
   eclipse lies at the conjunction where the companion is behind), searched over phases 0.1-0.9 with the
   transit duration; 3-sigma upper limit if absent.
3. Phase curve at the transit period (transits and secondary window masked, quarters detrended with a
   2-day window only for P < 15 d): fit of sin/cos at P (Doppler beaming, reflection) and P/2 (ellipsoidal).
   For an SB1 the expected beaming amplitude is ~4 K/c (Loeb & Gaudi 2003; alpha ~1 for a G star in the
   Kepler band, factor 3 - alpha + ... ~ 4 is a rough upper value, 3 a lower one).

Writes results/gaia_dr4/koi_hosts/kepler_checks.json and kepler_<koi>.png.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results" / "gaia_dr4" / "koi_hosts"
C_KMS = 299792.458

# KOI, KIC, period, t0 (BKJD), duration (h), Gaia solution: (e, omega deg, K km/s or None)
TARGETS = [
    ("K04024.01", 10714072, 8.406931, 133.42739, 1.866, (0.132, 328.5, 39.2)),   # Kepler-1541 b; SB1
    ("K02677.01", 9958387, 237.787237, 196.97103, 10.509, (0.549, 145.4, None)),
    ("K05850.01", 10991389, 303.226376, 344.05409, 1.802, (0.461, 136.0, None)),
    ("K01154.01", 10295951, 6.810824, 136.04667, 7.98574, (0.064, 213.1, 25.4)),  # known EB (control)
]


def secondary_phase(e, w_deg):
    """Phase of the secondary eclipse after the transit, exact for orbit e and omega of the primary.
    The companion's argument of periastron is omega + 180; the transit (companion in front) is at true anomaly
    90 - omega_c, the secondary at 270 - omega_c. The sign convention of omega in Gaia vs. the transit geometry
    is not checked here, so the whole phase range is also scanned."""
    wc = np.radians(w_deg + 180.0)

    def mean_anom(f):
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
        return E - e * np.sin(E)
    m1, m2 = mean_anom(np.pi / 2 - wc), mean_anom(3 * np.pi / 2 - wc)
    return float(((m2 - m1) / (2 * np.pi)) % 1)


def load(kic):
    from ttv.lightcurve import load_kepler
    d = load_kepler(kic)
    t, f, q = np.asarray(d["time"]), np.asarray(d["flux"]), np.asarray(d["quarter"])
    ok = np.isfinite(t) & np.isfinite(f)
    t, f, q = t[ok], f[ok], q[ok]
    for qq in np.unique(q):
        m = q == qq
        f[m] = f[m] / np.nanmedian(f[m])
    return t, f, q


def detrend(t, f, mask, window):
    """Running median of the unmasked points (window in days)."""
    out = np.empty_like(f)
    tm, fm = t[~mask], f[~mask]
    for i, ti in enumerate(t):
        a, b = np.searchsorted(tm, [ti - window / 2, ti + window / 2])
        out[i] = np.median(fm[a:b]) if b - a > 10 else np.nan
    return f / out


def phase(t, P, t0):
    return ((t - t0) / P + 0.5) % 1 - 0.5


def box(ph, f, centre, half):
    inn = np.abs(((ph - centre) + 0.5) % 1 - 0.5) < half
    out = (np.abs(((ph - centre) + 0.5) % 1 - 0.5) > 2 * half) & (np.abs(((ph - centre) + 0.5) % 1 - 0.5) < 6 * half)
    if inn.sum() < 5:
        return np.nan, np.nan
    d = np.median(f[out]) - np.mean(f[inn])
    err = np.std(f[out]) / np.sqrt(inn.sum())
    return float(d), float(err)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    res = {}
    for koi, kic, P, t0, dur_h, (e, w, K) in TARGETS:
        t, f, q = load(kic)
        dur = dur_h / 24
        half = 0.5 * dur / P
        intr = np.abs(phase(t, P, t0)) < 1.5 * half
        ph2 = secondary_phase(e, w)
        sec = np.abs(((phase(t, P, t0) - ph2) + 0.5) % 1 - 0.5) < 3 * half
        window = max(1.0, 4 * dur) if P > 15 else max(1.0, 4 * dur)
        fd = detrend(t, f, intr | sec, window)
        ok = np.isfinite(fd)
        t1, f1 = t[ok], fd[ok]
        ph = phase(t1, P, t0)
        depth, derr = box(ph, f1, 0.0, half)
        inner, _ = box(ph, f1, 0.0, half / 2)
        n = np.round((t1 - t0) / P).astype(int)
        odd = box(ph[n % 2 == 1], f1[n % 2 == 1], 0.0, half)
        even = box(ph[n % 2 == 0], f1[n % 2 == 0], 0.0, half)
        # secondary: scan +-0.05 around the expected phase
        scan = np.linspace(0.1, 0.9, 1601)
        sd = np.array([box(ph, f1, c, half)[0] for c in scan])
        se = box(ph, f1, ph2, half)[1]
        j = int(np.nanargmax(sd))
        rec = dict(kic=kic, period=P, n_points=int(len(t1)), depth_ppm=depth * 1e6, depth_err_ppm=derr * 1e6,
                   inner_over_full=inner / depth if depth else None,
                   odd_ppm=odd[0] * 1e6, odd_err=odd[1] * 1e6, even_ppm=even[0] * 1e6, even_err=even[1] * 1e6,
                   secondary_expected_phase=float(ph2 % 1), secondary_best_phase=float(scan[j] % 1),
                   secondary_best_ppm=float(sd[j] * 1e6), secondary_err_ppm=float(se * 1e6),
                   secondary_at_expected_ppm=float(box(ph, f1, ph2, half)[0] * 1e6))
        # phase curve: raw quarter-normalised flux, transits/secondary masked, per-quarter linear trend removed
        if P < 15:
            m = ~(intr | sec)
            tt, ff, qq = t[m], f[m], q[m]
            resid = np.empty_like(ff)
            for qv in np.unique(qq):
                s = qq == qv
                tm = tt[s]
                # 2-day running median would remove the 8-d signal; use a P-long boxcar (removes everything
                # that is not periodic at P) -- instead fit per quarter: poly(2) + harmonics jointly below
                resid[s] = ff[s]
            ph_all = 2 * np.pi * (tt - t0) / P
            cols = [np.sin(ph_all), np.cos(ph_all), np.sin(2 * ph_all), np.cos(2 * ph_all)]
            for qv in np.unique(qq):
                s = (qq == qv).astype(float)
                x = (tt - tt[qq == qv].mean()) / 45.0
                cols += [s, s * x, s * x ** 2]
            A = np.vstack(cols).T
            coef, *_ = np.linalg.lstsq(A, resid, rcond=None)
            r = resid - A @ coef
            sig = 1.4826 * np.median(np.abs(r))
            # correlated noise: errors from the scatter of the coefficient over 8 period-shuffled copies
            # (rotation and systematics at other periods give the same spread)
            alt = []
            for k, fac in enumerate(np.linspace(0.83, 1.21, 9)):
                if abs(fac - 1) < 0.02:
                    continue
                pa = 2 * np.pi * (tt - t0) / (P * fac)
                Aa = A.copy()
                Aa[:, 0], Aa[:, 1], Aa[:, 2], Aa[:, 3] = np.sin(pa), np.cos(pa), np.sin(2 * pa), np.cos(2 * pa)
                ca, *_ = np.linalg.lstsq(Aa, resid, rcond=None)
                alt.append(np.hypot(ca[0], ca[1]))
            amp1 = float(np.hypot(coef[0], coef[1]))
            # beaming is a sine: flux max at quadrature where the primary approaches (phase 0.75 for a transit at 0)
            rec.update(phase_curve=dict(sin_P_ppm=coef[0] * 1e6, cos_P_ppm=coef[1] * 1e6, amp_P_ppm=amp1 * 1e6,
                                        sin_P2_ppm=coef[2] * 1e6, cos_P2_ppm=coef[3] * 1e6,
                                        noise_amp_at_other_periods_ppm=[a * 1e6 for a in alt],
                                        white_err_ppm=float(sig * np.sqrt(2 / len(r)) * 1e6)))
            if K:
                rec["phase_curve"]["beaming_expected_ppm"] = [3 * K / C_KMS * 1e6, 4 * K / C_KMS * 1e6]
        res[koi] = rec
        print(koi, json.dumps(rec, default=float, indent=None)[:1500])
        # figure
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
        for a, c, lab in [(ax[0], 0.0, "transit"), (ax[1], ph2, "secondary (expected)")]:
            x = ((ph - c) + 0.5) % 1 - 0.5
            w = np.abs(x) < 8 * half
            bins = np.linspace(-8 * half, 8 * half, 61)
            idx = np.digitize(x[w], bins)
            yb = [np.mean(f1[w][idx == i]) if np.any(idx == i) else np.nan for i in range(1, len(bins))]
            a.plot(x[w] * P * 24, (f1[w] - 1) * 1e6, ",", color="0.7")
            a.plot(0.5 * (bins[1:] + bins[:-1]) * P * 24, (np.array(yb) - 1) * 1e6, "o-", ms=3)
            a.set_xlabel("hours from " + lab)
            a.set_ylabel("ppm")
            lim = max(3 * abs(depth) * 1e6, 300)
            a.set_ylim(-1.5 * lim, 0.7 * lim)
        fig.suptitle(f"{koi} (KIC {kic}), P = {P:.4f} d")
        fig.tight_layout()
        fig.savefig(OUT / f"kepler_{koi}.png", dpi=110)
        plt.close(fig)
    (OUT / "kepler_checks.json").write_text(json.dumps(res, default=float, indent=1))


if __name__ == "__main__":
    main()
