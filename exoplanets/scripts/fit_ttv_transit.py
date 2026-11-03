"""Transit shape of a TTV planet from transits stacked at their measured mid-times.

    .venv/bin/python scripts/fit_ttv_transit.py results/holczer_flagged/K00564.01 [--extra-times holczer.csv]
        [--mask results/kepler603/K00564.02 ...] [--rstar 1.01 --rstar-err 0.1]

Folding a planet with large TTVs on a linear ephemeris smears the transit, so the
catalogue depth, duration and radius are biased. Here every transit is cut out at
its own measured time and normalised by a quadratic baseline fitted to the data
just outside it (no flattening filter, which eats part of a long, shallow transit),
then rp/R*, a/R* and b are fitted to the stack. Errors: bootstrap over transits.
Also fits the catalogue linear ephemeris fold the same way, for comparison.
--extra-times: CSV with columns tc (BKJD) for epochs not timed here (e.g. Holczer).
--mask: other KOIs on the star; their measured transits are cut out.
Writes <dir>/transit_fit.json and transit_fit.png.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.lightcurve import gap_edge_mask, load_kepler
from ttv.model import TransitTemplate

R_SUN_IN_EARTH = 109.08


def cutouts(time, flux, tcs, duration, half=0.9):
    """dt and normalised flux of every transit with enough data on both sides."""
    dts, fs = [], []
    for tc in tcs:
        dt = time - tc
        near = np.abs(dt) < half
        out = near & (np.abs(dt) > 0.75 * duration)
        inside = np.abs(dt) < 0.5 * duration
        if out.sum() < 20 or inside.sum() < 0.5 * duration / 0.0204 or (dt[out] < 0).sum() < 8 or (dt[out] > 0).sum() < 8:
            continue
        base = np.polyval(np.polyfit(dt[out], flux[out], 2), dt[near])
        dts.append(dt[near])
        fs.append(flux[near] / base)
    return dts, fs


def fit_stack(dts, fs, initial):
    tmpl = TransitTemplate.fit(np.concatenate(dts), np.concatenate(fs), initial)
    return tmpl


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("target_dir")
    parser.add_argument("--extra-times", default=None)
    parser.add_argument("--mask", nargs="*", default=[])
    parser.add_argument("--rstar", type=float, default=1.0)
    parser.add_argument("--rstar-err", type=float, default=0.1)
    parser.add_argument("--catalogue", nargs=2, type=float, default=None, metavar=("T0", "P"),
                        help="linear ephemeris to compare with (BKJD, days)")
    parser.add_argument("--boot", type=int, default=100)
    args = parser.parse_args()
    d = Path(args.target_dir)
    s = json.loads((d / "summary.json").read_text())
    t = pd.read_csv(d / "transit_times.csv")
    tcs = t.tc[t.flag == "ok"].values
    if args.extra_times:
        extra = pd.read_csv(args.extra_times).tc.values
        far = np.min(np.abs(extra[:, None] - tcs[None, :]), axis=1) > 0.3 * s["period"]
        tcs = np.sort(np.concatenate([tcs, extra[far]]))

    lc = load_kepler(s["kic"])
    time, flux = lc["time"], lc["flux"]
    keep = ~gap_edge_mask(time)
    for m in args.mask:
        mt = pd.read_csv(Path(m) / "transit_times.csv")
        ms = json.loads((Path(m) / "summary.json").read_text())
        mdur = ms["template"]["duration_hours"] / 24
        for tc in mt.tc[mt.flag.isin(["ok", "step", "shared", "weak"])].dropna():
            keep &= np.abs(time - tc) > 0.75 * mdur + 0.05
    time, flux = time[keep], flux[keep]

    tp = s["template"]
    initial = TransitTemplate(s["period"], tp["rp"], tp["a"], tp["b"])
    dur = initial.duration
    dts, fs = cutouts(time, flux, tcs, dur)
    best = fit_stack(dts, fs, initial)
    rng = np.random.default_rng(1)
    boot = []
    for _ in range(args.boot):
        i = rng.integers(0, len(dts), len(dts))
        b = fit_stack([dts[j] for j in i], [fs[j] for j in i], best)
        boot.append((b.rp, b.a, b.b, b.depth, b.duration))
    boot = np.array(boot)
    rp_err = np.std(boot[:, 0])
    rstar = args.rstar
    radius = best.rp * rstar * R_SUN_IN_EARTH
    radius_err = radius * np.hypot(rp_err / best.rp, args.rstar_err / rstar)
    # stellar density from a/R* (circular orbit), solar units
    rho = (best.a ** 3) * 3 * np.pi / (6.674e-8 * (s["period"] * 86400) ** 2) / 1.41
    result = {"n_transits": len(dts), "rp_rs": best.rp, "rp_rs_err": rp_err, "a_rs": best.a,
              "a_rs_range": list(np.percentile(boot[:, 1], [16, 84])), "b": best.b,
              "b_range": list(np.percentile(boot[:, 2], [16, 84])), "depth_ppm": best.depth * 1e6,
              "depth_ppm_err": np.std(boot[:, 3]) * 1e6, "duration_h": best.duration * 24,
              "duration_h_err": np.std(boot[:, 4]) * 24, "radius_earth": radius, "radius_earth_err": radius_err,
              "rstar": rstar, "stellar_density_solar_circular": rho}

    if args.catalogue:
        T0, P = args.catalogue
        n = np.arange(np.ceil((time.min() - T0) / P), np.floor((time.max() - T0) / P) + 1)
        cdts, cfs = cutouts(time, flux, T0 + n * P, dur)
        cat = fit_stack(cdts, cfs, best)
        result["linear_fold"] = {"n_transits": len(cdts), "rp_rs": cat.rp, "depth_ppm": cat.depth * 1e6,
                                 "duration_h": cat.duration * 24, "radius_earth": cat.rp * rstar * R_SUN_IN_EARTH}
    (d / "transit_fit.json").write_text(json.dumps(result, indent=2, default=float))
    print(json.dumps(result, indent=2, default=float))

    fig, axes = plt.subplots(1, 2 if args.catalogue else 1, figsize=(12, 4.2), squeeze=False, sharey=True)
    panels = [(axes[0, 0], dts, fs, best, f"stacked at measured times ({len(dts)} transits)")]
    if args.catalogue:
        panels.append((axes[0, 1], cdts, cfs, cat, f"folded on the linear ephemeris ({len(cdts)})"))
    grid = np.linspace(-0.9, 0.9, 1000)
    for ax, x, y, tm, title in panels:
        x, y = np.concatenate(x), np.concatenate(y)
        ax.plot(x * 24, (y - 1) * 1e6, ".", ms=1, color="0.75")
        bins = np.arange(-0.9, 0.9, 0.5 / 24)
        idx = np.digitize(x, bins)
        ax.plot((bins[:-1] + 0.25 / 24) * 24, [(np.median(y[idx == k]) - 1) * 1e6 if np.any(idx == k) else np.nan
                                               for k in range(1, len(bins))], "o", ms=4, color="#2a6fdb")
        ax.plot(grid * 24, (tm(grid) - 1) * 1e6, color="#d1495b", label=f"depth {tm.depth*1e6:.0f} ppm, {tm.duration*24:.1f} h")
        ax.set_ylim(min(-1500, -1.4e6 * best.depth), 800)
        ax.set_xlabel("Hours from mid-transit")
        ax.set_title(title)
        ax.legend(loc="lower right", fontsize=9)
    axes[0, 0].set_ylabel("Flux - 1 [ppm]")
    fig.suptitle(s["name"])
    fig.tight_layout()
    fig.savefig(d / "transit_fit.png", dpi=140)


if __name__ == "__main__":
    main()
