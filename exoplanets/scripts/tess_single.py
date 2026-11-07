"""Does TESS see the single-transit candidates again? A blind dip search and the periods TESS excludes.

    .venv/bin/python scripts/tess_single.py <out_dir> <kic> <tc_bkjd> <depth_ppm> <t14_h> <b> [<kic> ...] [--inject 300]

For each Kepler single transit (depth = (Rp/R*)^2, T14 and b from scripts/single_fit.py):
1. The best TESS light curve of every sector (scripts/tess_sample.load_sectors: SPOC, then
   TESS-SPOC, then QLP), averaged onto 30-min bins.
2. Box depth on a 0.01-d grid of centres: mean flux in the box of the Kepler T14 against a
   linear baseline fitted to the data from 0.05 d to T14 outside the box on both sides (>= 70%
   of the box and >= 50% of each side present). The error of a box in each sector is the
   robust scatter of all box depths of that sector, so it includes the red noise.
3. The template is the Kepler transit (batman, quadratic limb darkening u = (0.40, 0.25), a/R*
   from T14, k and b), so the box depth expected in TESS is the mean of the template in the box.
   Injecting that template at random times of the TESS data and measuring it in the same way
   gives the recovery factor (detrending losses) and checks the errors.
4. Blind: the deepest boxes in TESS (S/N), each with its plot.
5. Periods: on a log grid fine enough that the predicted times move by < T14/5 between
   neighbours (P from 20 d to 6000 d), the periods not excluded by Kepler (no other transit
   where >= 70% of its cadences exist) are tested with TESS: every epoch tc + nP that falls on
   TESS data gives a box depth; their weighted mean D +- s against the expected depth E. The
   period is excluded when (E - D) / s > 3, it is a possible detection when D / s > 3 and
   (D - E) / s < 3.
Writes <out_dir>/tess_<kic>.png, tess_<kic>_periods.csv and prints the fractions of the allowed
periods (uniform in log P) that TESS covers and excludes.
"""
import argparse
import sys
from pathlib import Path

import batman
import matplotlib
import numpy as np
import pandas as pd
from scipy import optimize

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from tess_sample import load_sectors, rebin  # noqa: E402
from ttv.lightcurve import load_kepler  # noqa: E402

U = [0.40, 0.25]
STEP = 0.01


def template(depth_ppm, t14_h, b):
    """Kepler transit shape as a function of time from mid-transit (d), at P = 1000 d."""
    k, T = np.sqrt(depth_ppm * 1e-6), t14_h / 24

    def t14(a):
        inc = np.arccos(b / a)
        return 1000 / np.pi * np.arcsin(np.sqrt((1 + k) ** 2 - b**2) / a / np.sin(inc))
    a = optimize.brentq(lambda a: t14(a) - T, b + 1.01, 1e5)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc = 0.0, 1000.0, k, a, np.degrees(np.arccos(b / a))
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, U, "quadratic"

    def f(dt):
        dt = np.atleast_1d(np.asarray(dt, float))
        m = batman.TransitModel(p, dt, supersample_factor=7, exp_time=0.0208)
        return m.light_curve(p)
    return f


def box_depths(t, f, T, centres):
    """Box depth and white error at each centre (nan where the coverage is too poor)."""
    cad = np.median(np.diff(t))
    d = np.full(len(centres), np.nan); e = np.full(len(centres), np.nan)
    lo_all = np.searchsorted(t, centres - T / 2 - T - 0.05)
    hi_all = np.searchsorted(t, centres + T / 2 + T + 0.05)
    for i, c in enumerate(centres):
        tt, ff = t[lo_all[i]:hi_all[i]] - c, f[lo_all[i]:hi_all[i]]
        inn = np.abs(tt) < T / 2
        left = (tt < -T / 2 - 0.05); right = (tt > T / 2 + 0.05)
        if inn.sum() < 0.7 * T / cad or left.sum() < 0.5 * T / cad or right.sum() < 0.5 * T / cad:
            continue
        out = left | right
        c1, c0 = np.polyfit(tt[out], ff[out], 1)
        r = ff[out] - (c0 + c1 * tt[out])
        base = c0 + c1 * tt[inn]
        d[i] = 1 - np.mean(ff[inn] / base)
        s = np.std(r)
        e[i] = s * np.sqrt(1 / inn.sum() + 1 / out.sum())
    return d, e


def sectors(kic, T):
    out = []
    for name, author, exptime, t, f in load_sectors(kic):
        t, f = rebin(t, f, exptime, 1800)
        o = np.argsort(t); t, f = t[o], f[o]
        med = np.nanmedian(f)
        bad = np.abs(f - med) > 6 * 1.4826 * np.nanmedian(np.abs(f - med))
        t, f = t[~bad], f[~bad] / med
        out.append(dict(name=name, author=author, t=t, f=f))
    return out


def measure(secs, T, inject=None):
    """Box depths on the grid for every sector; inject = (fn, times) adds the template."""
    rows = []
    for s in secs:
        t, f = s["t"], s["f"].copy()
        if inject is not None:
            fn, times = inject
            for c in times:
                m = np.abs(t - c) < T
                if m.any():
                    f[m] *= fn(t[m] - c)
        g = np.arange(t[0] + T, t[-1] - T, STEP)
        d, e = box_depths(t, f, T, g)
        ok = np.isfinite(d)
        sig = 1.4826 * np.nanmedian(np.abs(d[ok] - np.nanmedian(d[ok]))) if ok.sum() > 20 else np.nan
        rows.append(dict(name=s["name"], author=s["author"], grid=g, d=d, e=e, sig=sig))
    return rows


def lookup(meas, times):
    """Depth and error (red-noise sector error) of the box centred nearest each time."""
    D = np.full(len(times), np.nan); S = np.full(len(times), np.nan)
    for m in meas:
        g = m["grid"]
        i = np.round((times - g[0]) / STEP).astype(int)
        ok = (i >= 0) & (i < len(g))
        j = np.where(ok)[0]
        D[j] = m["d"][i[j]]; S[j] = np.where(np.isfinite(m["d"][i[j]]), m["sig"], np.nan)
    return D, S


def period_grid(tc, T, tmax, pmin=20.0, pmax=6000.0):
    span = max(abs(tmax - tc), 1.0)
    r = 1 + T / (5 * span)
    return pmin * r ** np.arange(int(np.log(pmax / pmin) / np.log(r)) + 1)


def kepler_allowed(kic, tc, T, P):
    lc = load_kepler(kic)
    ts = np.sort(lc["time"][np.isfinite(lc["flux"])])
    need = 0.7 * T / 0.020434
    ok = np.ones(len(P), bool)
    nmax = int((ts[-1] - ts[0]) / P.min()) + 2
    for n in range(-nmax, nmax + 1):
        if n == 0:
            continue
        c = tc + n * P
        inside = (c > ts[0] - T) & (c < ts[-1] + T)
        if not inside.any():
            continue
        lo = np.searchsorted(ts, c[inside] - T / 2); hi = np.searchsorted(ts, c[inside] + T / 2)
        bad = np.zeros(len(P), bool); bad[inside] = (hi - lo) >= need
        ok &= ~bad
    return ok


def tess_test(meas, tc, P, E, tmin, tmax):
    """Weighted mean TESS box depth over all epochs of each period."""
    num = np.zeros(len(P)); den = np.zeros(len(P)); nep = np.zeros(len(P), int)
    for n in range(int((tmin - tc) / P.max()) - 1, int((tmax - tc) / P.min()) + 2):
        if n == 0:
            continue
        c = tc + n * P
        inside = (c > tmin) & (c < tmax)
        if not inside.any():
            continue
        D, S = lookup(meas, c[inside])
        ok = np.isfinite(D) & np.isfinite(S)
        idx = np.where(inside)[0][ok]
        num[idx] += D[ok] / S[ok] ** 2; den[idx] += 1 / S[ok] ** 2; nep[idx] += 1
    with np.errstate(invalid="ignore", divide="ignore"):
        Dm = num / den; s = 1 / np.sqrt(den)
    return Dm, s, nep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("cases", nargs="+")
    ap.add_argument("--inject", type=int, default=300)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    c = a.cases
    for k in range(0, len(c), 5):
        kic, tc, depth, t14, b = int(c[k]), float(c[k + 1]), float(c[k + 2]), float(c[k + 3]), float(c[k + 4])
        T = t14 / 24
        fn = template(depth, t14, b)
        x = np.linspace(-T / 2, T / 2, 400)
        E0 = 1 - fn(x).mean()                                    # expected box depth (no losses)
        secs = sectors(kic, T)
        meas = measure(secs, T)
        tmin = min(s["t"][0] for s in secs); tmax = max(s["t"][-1] for s in secs)
        print(f"KIC {kic}: {len(secs)} TESS sectors ({', '.join(s['name'] + ' ' + s['author'] for s in secs)}); "
              f"expected box depth {E0 * 1e6:.0f} ppm", flush=True)
        for m in meas:
            print(f"  sector {m['name']:>3} {m['author']:9}: box error (red) {m['sig'] * 1e6:5.0f} ppm, "
                  f"white {np.nanmedian(m['e']) * 1e6:5.0f} ppm, S/N of one transit {E0 / m['sig']:.1f}", flush=True)

        # injection: recovery factor and the error scale
        rng = np.random.default_rng(11)
        grid = np.concatenate([m["grid"][np.isfinite(m["d"])] for m in meas])
        times = rng.choice(grid, size=min(a.inject, len(grid)), replace=False)
        rec, pull = [], []
        for chunk in np.array_split(times, max(1, len(times) // 15)):
            # spaced injections in one pass: keep those at least 3 T apart
            chunk = np.sort(chunk)
            keep = [chunk[0]]
            for t_ in chunk[1:]:
                if t_ - keep[-1] > 3 * T:
                    keep.append(t_)
            keep = np.array(keep)
            mi = measure(secs, T, (fn, keep))
            D1, S1 = lookup(mi, keep); D0, _ = lookup(meas, keep)
            ok = np.isfinite(D1) & np.isfinite(D0)
            rec += list(D1[ok] / E0); pull += list(((D1 - E0) / S1)[ok])
        rec, pull = np.array(rec), np.array(pull)
        f_rec = np.median(rec)
        E = E0 * f_rec
        print(f"  injected {len(rec)}: recovered depth {f_rec:.2f} x expected (16-84% {np.percentile(rec, 16):.2f}-"
              f"{np.percentile(rec, 84):.2f}); pull (D - E0)/s: median {np.median(pull):+.2f}, robust sd "
              f"{1.4826 * np.median(np.abs(pull - np.median(pull))):.2f}", flush=True)

        # blind search
        allg = np.concatenate([m["grid"] for m in meas]); alld = np.concatenate([m["d"] for m in meas])
        alls = np.concatenate([np.full(len(m["grid"]), m["sig"]) for m in meas])
        snr = alld / alls
        order = np.argsort(-np.nan_to_num(snr, nan=-1e9))
        top = []
        for i in order:
            if all(abs(allg[i] - t_) > 2 * T for t_ in top):
                top.append(allg[i])
            if len(top) == 5:
                break
        print("  deepest TESS boxes: " + "; ".join(
            f"BKJD {t_:.2f} (BTJD {t_ + 2454833 - 2457000:.2f}): {alld[allg == t_][0] * 1e6:.0f} ppm, "
            f"S/N {snr[allg == t_][0]:.1f}" for t_ in top), flush=True)
        sel = np.isfinite(snr)
        n_eff = sel.sum() * STEP / T
        print(f"  {sel.sum()} box centres (~{n_eff:.0f} independent): Gaussian expectation of the best S/N "
              f"~{np.sqrt(2 * np.log(n_eff)):.1f}", flush=True)

        # periods
        P = period_grid(tc, T, tmax)
        okK = kepler_allowed(kic, tc, T, P)
        Dm, s, nep = tess_test(meas, tc, P / 1.0, E, tmin, tmax)
        cov = okK & (nep > 0)
        excl = cov & ((E - Dm) / s > 3)
        det = cov & (Dm / s > 3) & ((Dm - E) / s < 3)               # significant and not deeper than the transit
        lw = np.log(P)
        w = np.gradient(lw)
        rows = []
        for lo, hi in ((20, 300), (300, 1000), (1000, 3000), (3000, 6000)):
            r = (P >= lo) & (P < hi)
            allowed = okK & r
            if not allowed.any():
                continue
            fa = np.sum(w[allowed]) / np.sum(w[r])
            fc = np.sum(w[cov & r]) / np.sum(w[allowed]); fe = np.sum(w[excl & r]) / np.sum(w[allowed])
            fd = np.sum(w[det & r]) / np.sum(w[allowed])
            rows.append((lo, hi, fa, fc, fe, fd))
            print(f"  P {lo}-{hi} d: allowed by Kepler {fa:.0%}; of those TESS covers {fc:.0%}, excludes {fe:.0%}, "
                  f"possible detections {fd:.1%}", flush=True)
        allowed = okK & (P >= 20)
        fe_all = np.sum(w[excl]) / np.sum(w[allowed])
        print(f"  all allowed periods 20-6000 d (uniform in log P): TESS excludes {fe_all:.0%}", flush=True)
        df = pd.DataFrame(dict(period=P, kepler_allowed=okK, tess_epochs=nep, tess_depth_ppm=Dm * 1e6,
                               tess_err_ppm=s * 1e6, excluded=excl, detection=det))
        df[okK & (nep > 0)].to_csv(out / f"tess_{kic}_periods.csv", index=False, float_format="%.6g")
        if det.any():
            dd = df[det]
            best = dd.iloc[np.argmax(dd.tess_depth_ppm / dd.tess_err_ppm)]
            print(f"  best 'detection' period {best.period:.3f} d: {best.tess_depth_ppm:.0f} +- {best.tess_err_ppm:.0f} ppm "
                  f"over {int(best.tess_epochs)} epochs", flush=True)

        # figure
        fig = plt.figure(figsize=(12, 9))
        ax0 = fig.add_subplot(3, 1, 1)
        for m, s_ in zip(meas, secs):
            ax0.plot(s_["t"], (s_["f"] - 1) * 1e6, ".", ms=1, color="gray")
        ax0.set_ylim(-6 * E0 * 1e6, 4 * E0 * 1e6)
        for t_ in top:
            ax0.axvline(t_, color="r", lw=0.6)
        ax0.set_title(f"KIC {kic}: TESS 30-min flux, ppm (red: deepest boxes)", fontsize=9)
        ax1 = fig.add_subplot(3, 1, 2)
        ax1.plot(allg, snr, ",", color="k"); ax1.axhline(E / np.nanmedian(alls), color="r", lw=0.8)
        ax1.set_ylabel("box S/N"); ax1.set_title(f"box depth / sector error (red: expected transit, "
                                                  f"{E * 1e6:.0f} ppm after losses)", fontsize=9)
        ax2 = fig.add_subplot(3, 1, 3)
        ax2.semilogx(P[cov], ((E - Dm) / s)[cov], ",", color="b", alpha=0.5)
        ax2.axhline(3, color="r", lw=0.8); ax2.axhline(0, color="g", lw=0.8)
        ax2.set_xlabel("period, d"); ax2.set_ylabel("(expected - TESS) / err")
        ax2.set_title("periods allowed by Kepler with a TESS epoch: above the red line excluded (3 sigma); near green: "
                      "a transit of the expected depth", fontsize=9)
        fig.tight_layout(); fig.savefig(out / f"tess_{kic}.png", dpi=80); plt.close(fig)
        for i, t_ in enumerate(top[:3]):
            s_ = next(s for s in secs if s["t"][0] <= t_ <= s["t"][-1])
            m = np.abs(s_["t"] - t_) < 2.5
            fig, ax = plt.subplots(figsize=(7, 3))
            ax.plot(s_["t"][m] - t_, (s_["f"][m] - 1) * 1e6, ".", color="gray")
            xx = np.linspace(-2.5, 2.5, 500)
            ax.plot(xx, (fn(xx) - 1) * 1e6 + np.nanmedian((s_["f"][m] - 1) * 1e6), "r-", lw=1)
            ax.set_title(f"KIC {kic} TESS box at BKJD {t_:.2f} (sector {s_['name']}), red: the Kepler transit", fontsize=9)
            fig.tight_layout(); fig.savefig(out / f"tess_{kic}_box{i + 1}.png", dpi=80); plt.close(fig)


if __name__ == "__main__":
    main()
