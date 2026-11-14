"""Injection-recovery through the whole K2 young-brown-dwarf search (scripts/k2_young_bd.py).

    .venv/bin/python scripts/k2_young_bd_inject.py [--source pdcsap|everest] [--per-lc 20]

For every usable light curve of <out>/per_lc.csv, --per-lc planets are injected into the raw
normalised flux (before any cleaning):
- P log-uniform 0.3-20 d, R_p log-uniform 1.5-15 R_E, b uniform 0-0.9, random phase;
- host mass and radius as in per_lc.csv, circular orbit, quadratic limb darkening
  u = (0.6, 0.2) (late M in the Kepler band), 29.4-min integration;
- the depth is diluted by the light-curve's dilution factor.
Each injected light curve goes through clean() and the iterated BLS of k2_young_bd.py in the
period range that holds P (1-40 d or 0.2-1 d). Recovered: in any pass, a BLS period within 1 %
of P, P/2 or 2P, a transit of that solution within one duration of an injected transit, and its
S/N above the threshold of that range (99th percentile of the inverted-light-curve S/N of the
data run, best of its passes). The predicted S/N of each trial is computed exactly as R_min in
k2_young_bd.py, so the result is the recovery fraction against predicted S/N (the calibration of
the analytic S/N 9 step; from P >= 1 d, the range of the limits), and the completeness on the
(P, R_p) grid.
Writes <out>/injections.csv, <out>/injection_calibration.csv, <out>/injection_recovery.png and
<out>/limits.csv (N_eff with the calibrated recovery and 90 % upper limits, all regions and each
region separately), and prints them.
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import batman
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402

U = [0.6, 0.2]


def transit_model(t, t0, P, k_rp, a_rs, b):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a = t0, P, k_rp, a_rs
    p.inc = np.degrees(np.arccos(b / a_rs))
    p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, U, "quadratic"
    m = batman.TransitModel(p, t, supersample_factor=7, exp_time=k.CAD)
    return m.light_curve(p)


def predicted_snr(row, P, rp_re, b):
    """S/N as in k2_young_bd.rmin, for this planet's own duration and b."""
    a = k.a_rsun(row["m_sun"], P)
    T14_h = P / np.pi * np.arcsin(min(1.0, row["r_sun"] / a)) * np.sqrt(max(1 - b**2, 1e-3)) * 24
    sig = np.array([row[f"sig{h:g}h_ppm"] for h in k.DUR_H]) * 1e-6 / max(row["dil_eff"], 1e-6)
    rec = np.array([row[f"rec{h:g}h"] for h in k.DUR_H])
    s = np.exp(np.interp(np.log(T14_h), np.log(k.DUR_H), np.log(sig))) \
        * np.sqrt(np.clip(T14_h, 1, None) / T14_h)
    rr = np.interp(np.log(T14_h), np.log(k.DUR_H), rec)
    N = row["covered_d"] / P
    depth = (rp_re * k.R_EARTH_RSUN / row["r_sun"]) ** 2
    return 0.9 * rr * depth / s * np.sqrt(N), N, T14_h


def run_lc(args):
    row, n, seed, source, thrs = args
    rng = np.random.default_rng(seed)
    t, f, _, _ = k.load(row["epic"], row["campaign"], source)
    fin = np.isfinite(f)
    out = []
    for _ in range(n):
        P = float(np.exp(rng.uniform(np.log(0.3), np.log(20))))
        rp = float(np.exp(rng.uniform(np.log(1.5), np.log(15))))
        b = float(rng.uniform(0, 0.9))
        t0 = float(t[fin][0] + rng.uniform(0, P))
        a_rs = k.a_rsun(row["m_sun"], P) / row["r_sun"]
        kr = rp * k.R_EARTH_RSUN / row["r_sun"]
        model = transit_model(t, t0, P, kr, a_rs, b)
        g = f * (1 - row["dil_eff"] * (1 - model))
        r, _, _ = k.clean(t, g)
        sig = np.array([row[f"sig{h:g}h_ppm"] for h in k.DUR_H]) * 1e-6
        # the passes of the search; found if any pass matches above the threshold
        best, n_pass, found = None, 0, False
        ps = dict(p=np.nan, t0=np.nan, dur_h=np.nan, depth=np.nan, ntr=0, snr=0.0)
        pre = "" if P >= k.BLS_RANGES[""][0] else "s"
        thr = thrs[pre]
        for ps in k.bls_passes(t, r, sig, prange=k.BLS_RANGES[pre]):
            n_pass += 1
            per_ok = any(abs(ps["p"] / x - 1) < 0.01 for x in (P, P / 2, 2 * P))
            dt = ((ps["t0"] - t0 + P / 2) % P) - P / 2
            ep_ok = abs(dt) < max(ps["dur_h"] / 24, 1 / 24)
            if per_ok and ep_ok and (best is None or ps["snr"] > best[0]["snr"]):
                best = (ps, per_ok, ep_ok, n_pass)
            if per_ok and ep_ok and ps["snr"] > thr:
                found = True
                break
        res, per_ok, ep_ok, n_pass = best if best else (ps, False, False, n_pass)
        Pr = res["p"]
        snr_pred, N, T14 = predicted_snr(row, P, rp, b)
        n_in = int(np.sum(np.isfinite(r) & (np.abs(((t - t0 + P / 2) % P) - P / 2) < T14 / 48)
                          ) > 0)
        out.append(dict(epic=row["epic"], campaign=row["campaign"], region=row["region"],
                        P=P, rp=rp, b=b, t14_h=T14, n_exp=N, snr_pred=snr_pred,
                        bls_p=Pr, bls_snr=res["snr"], per_ok=per_ok, ep_ok=ep_ok,
                        bls_pass=n_pass, any_in_transit_data=bool(n_in), found=found))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=k.SOURCES, default="pdcsap")
    ap.add_argument("--out", default=None, help="default results/k2_young_bd[/everest]")
    ap.add_argument("--per-lc", type=int, default=20)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    out = ROOT / (args.out or ("results/k2_young_bd" + ("/everest" if args.source == "everest"
                                                         else "")))
    d = pd.read_csv(out / "per_lc.csv", dtype={"epic": str})
    u = d[d.usable].copy()
    u["dil_eff"] = u.dilution.fillna(1.0)
    thrs = {pre: float(np.percentile(u[f"{pre}inv_snr"], 99)) for pre in k.BLS_RANGES}
    thr = thrs[""]
    print(f"{len(u)} light curves, {args.per_lc} planets each; threshold S/N {thr:.1f} "
          f"(1-40 d), {thrs['s']:.1f} (0.2-1 d)")
    jobs = [(row, args.per_lc, 1000 + i, args.source, thrs)
            for i, row in enumerate(u.to_dict("records"))]
    rows = []
    with ProcessPoolExecutor(args.workers) as ex:
        for r in ex.map(run_lc, jobs):
            rows += r
    inj = pd.DataFrame(rows)
    inj.to_csv(out / "injections.csv", index=False)

    # recovery against predicted S/N (planets with >= 2 expected transits, P >= 1 d)
    m = inj[(inj.n_exp >= 2) & (inj.P >= k.BLS_RANGES[""][0])]
    bins = np.array([0, 3, 6, 9, 12, 15, 18, 21, 25, 30, 40, 60, 100, 1e9])
    cal = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = m[(m.snr_pred >= lo) & (m.snr_pred < hi)]
        if len(s):
            cal.append((lo, hi, len(s), s.found.mean()))
    cal = pd.DataFrame(cal, columns=["snr_lo", "snr_hi", "n", "recovered"])
    cal.to_csv(out / "injection_calibration.csv", index=False)
    print("recovery against predicted S/N (>= 2 transits expected, P >= 1 d):")
    print(cal.round(3).to_string(index=False))
    x = np.array([0.5 * (a + min(b, 200)) for a, b in zip(cal.snr_lo, cal.snr_hi)])
    half = np.interp(0.5, np.maximum.accumulate(cal.recovered.to_numpy()), x)
    print(f"50 % recovery at predicted S/N ~ {half:.1f}")
    sh = inj[(inj.n_exp >= 2) & (inj.P < k.BLS_RANGES[""][0])]
    for lo, hi in [(0, 20), (20, 40), (40, 100), (100, 1e9)]:
        g = sh[(sh.snr_pred >= lo) & (sh.snr_pred < hi)]
        print(f"  P < 1 d, predicted S/N {lo:g}-{hi:g}: {len(g)} injected, "
              f"recovered {g.found.mean():.2f}")

    # completeness grid
    pe, re_ = np.geomspace(0.3, 20, 7), np.geomspace(1.5, 15, 7)
    grid = np.full((len(re_) - 1, len(pe) - 1), np.nan)
    for i in range(len(re_) - 1):
        for j in range(len(pe) - 1):
            s = inj[(inj.rp >= re_[i]) & (inj.rp < re_[i + 1]) & (inj.P >= pe[j]) & (inj.P < pe[j + 1])]
            if len(s) >= 5:
                grid[i, j] = s.found.mean()
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    im = ax[0].pcolormesh(pe, re_, grid, vmin=0, vmax=1, cmap="viridis")
    for i in range(len(re_) - 1):
        for j in range(len(pe) - 1):
            if np.isfinite(grid[i, j]):
                ax[0].text(np.sqrt(pe[j] * pe[j + 1]), np.sqrt(re_[i] * re_[i + 1]),
                           f"{grid[i, j]:.2f}", ha="center", va="center", fontsize=8,
                           color="w" if grid[i, j] < 0.6 else "k")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("period (d)"); ax[0].set_ylabel("planet radius (R$_\\oplus$)")
    ax[0].set_title(f"completeness ({args.source}, {len(inj)} injections, S/N > {thr:.1f}; "
                    f"{thrs['s']:.1f} at P < 1 d)",
                    fontsize=10)
    fig.colorbar(im, ax=ax[0])
    ax[1].plot(x, cal.recovered, "o-")
    ax[1].axvline(9, color="k", ls=":", lw=0.8)
    ax[1].axvline(thr, color="k", ls="--", lw=0.8)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("predicted S/N"); ax[1].set_ylabel("fraction recovered")
    ax[1].set_title("calibration of the analytic S/N", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "injection_recovery.png", dpi=110)
    print(f"written {out / 'injections.csv'}, {out / 'injection_recovery.png'}")
    limits(u, cal, out)


def calibrated_recovery(cal):
    """Recovery fraction as a function of analytic S/N, from injection_calibration.csv
    (made non-decreasing, interpolated in log S/N)."""
    xs = np.array([np.sqrt(max(a, 1) * min(b, 200)) for a, b in zip(cal.snr_lo, cal.snr_hi)])
    ys = np.maximum.accumulate(cal.recovered.to_numpy())  # recovery cannot fall with S/N

    def C(snr):
        return np.interp(np.log(np.maximum(snr, 1e-3)), np.log(xs), ys, left=0, right=ys[-1])
    return C


def neff(u, C, radii, periods=np.geomspace(1, 20, 15), b=0.5):
    """N_eff(P, R) = sum over objects (best campaign) of P_transit * C(S/N); columns P, R, w."""
    rec = []
    for row in u.to_dict("records"):
        for P in periods:
            ptr = min(1.0, row["r_sun"] / k.a_rsun(row["m_sun"], P))
            for R in radii:
                snr, N, _ = predicted_snr(row, P, R, b)
                rec.append((row["twomass"], P, R, ptr * (C(snr) if N >= 2 else 0.0)))
    r = pd.DataFrame(rec, columns=["obj", "P", "R", "w"])
    best = r.groupby(["obj", "P", "R"]).w.max().reset_index()  # best campaign per object
    return best.groupby(["P", "R"]).w.sum().reset_index()


def limits(u, cal, out):
    """N_eff with the calibrated recovery C(predicted S/N) instead of a step at a threshold:
    N_eff(R, P) = sum over objects (best campaign) of P_transit(P) * C(S/N(R, P, b = 0.5)).
    90 % upper limit on the fraction with such a planet for no detection: 2.3 / N_eff; expected
    yield for eta = 0.20 (2-4 R_E, Sestovic & Demory 2020)."""
    C = calibrated_recovery(cal)
    radii = [2.0, 3.0, 4.0, 6.0, 11.2]
    rows = []
    for region, g in [("all", u), ("USco", u[u.region == "USco"]),
                      ("Tau", u[u.region == "Tau"]), ("Oph", u[u.region == "Oph"])]:
        ne = neff(g, C, radii)
        for R in radii:
            n = ne[ne.R == R].w.mean()  # log-uniform in P, 1-20 d
            rows.append(dict(region=region, n_obj=g.twomass.nunique(), R=R, neff=n,
                             limit90=2.3 / n if n > 0 else np.inf))
    lim = pd.DataFrame(rows)
    lim.to_csv(out / "limits.csv", index=False)
    print("\nN_eff (P log-uniform in 1-20 d) and 90% limits for no detection:")
    print(lim.round(3).to_string(index=False))
    a = lim[lim.region == "all"].set_index("R").neff
    print(f"expected detections for eta = 0.20 at 2-4 R_E: {0.2 * a[2.0]:.2f} - {0.2 * a[4.0]:.2f}"
          f" (3 R_E: {0.2 * a[3.0]:.2f})")


if __name__ == "__main__":
    main()
