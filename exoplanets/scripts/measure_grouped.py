"""Group timing of a KOI whose single transits are too shallow to time one by one.

    .venv/bin/python scripts/measure_grouped.py K00157.01
    .venv/bin/python scripts/measure_grouped.py K01884.02 --mask results/holczer_flagged/K01884.01 --out results/nbody/koi1884/K01884.02

Writes results/<koi>/grouped/group_times.csv, summary.json and oc_grouped.png.
`run_grouped` is also used by scripts/run_grouped_sample.py and by the
injection tests on real light curves.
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

from ttv.anomaly import oc_metrics
from ttv.grouped import flag_group_displaced, measure_grouped
from ttv.koi import get_koi
from ttv.lightcurve import flatten, gap_edge_mask, load_kepler
from ttv.model import template_from_duration
from ttv.oc import fit_linear_ephemeris
from ttv.timing import stack_transits


def prepare(kic, duration, drop=None, inject=None):
    """Light curve as in measure_oc.run_target. inject: function(time) -> flux factor (tests)."""
    lc = load_kepler(kic)
    time, flux = lc["time"], lc["flux"]
    if inject is not None:
        flux = flux * inject(time)
    flux_flat = flatten(time, flux, window_days=max(1.0, 4 * duration))
    keep = ~gap_edge_mask(time)
    if drop is not None:
        keep &= ~drop(time)
    return time[keep], flux[keep], flux_flat[keep]


def run_grouped(name, kic, period, t0, duration, template, out_dir=None, drop=None, inject=None,
                light_curve=None, quiet=False):
    """Two passes: groups at the catalogue ephemeris, then at the ephemeris fitted to the groups."""
    time, flux, flux_flat = light_curve or prepare(kic, duration, drop, inject)
    for pass_no in (1, 2):
        groups, k, tried, offsets = measure_grouped(time, flux, flux_flat, template, period, t0, duration)
        good = groups[groups.flag == "ok"] if len(groups) else groups
        if k is None or len(good) < 3 or pass_no == 2:
            break
        tc = t0 + period * good.epoch.values + good.offset.values
        t0, period, _, _ = fit_linear_ephemeris(good.epoch.values, tc, good.offset_err.values)

    summary = {"name": name, "kic": kic, "k": k, "tried": tried.to_dict(orient="records"),
               "t0_bkjd": t0, "period": period, "duration_h": duration * 24}
    if len(groups):
        # offsets (and the per-group curves) are on the grid of the ephemeris of this pass
        flag_group_displaced(groups, offsets, duration)
        groups["tc"] = t0 + period * groups.epoch + groups.offset
        good = groups[groups.flag == "ok"]
        if len(good) >= 2:
            t0_fit, p_fit, _, _ = fit_linear_ephemeris(good.epoch.values, good.tc.values, good.offset_err.values)
        else:
            t0_fit, p_fit = t0, period
        groups["oc"] = groups.tc - (t0_fit + p_fit * groups.epoch)
        metrics_in = groups.rename(columns={"offset_err": "tc_err"})
        metrics = oc_metrics(metrics_in, p_fit, duration, min_ok=4, min_frac_ok=0.5)
        for key in ("odd_even_depth_sigma", "max_jump_h", "n_weak", "n_step", "n_shared"):
            metrics.pop(key, None)
        metrics["n_single"] = int((groups.flag == "single").sum())
        metrics["n_groups"] = len(groups)
        if k is None:
            metrics["category"] = "insufficient"
        summary.update(metrics, period=p_fit, t0_bkjd=t0_fit)
    else:
        summary.update(category="insufficient", n_ok=0, n_groups=0)

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        if len(groups):
            groups.drop(columns="_curve").to_csv(out_dir / "group_times.csv", index=False, float_format="%.6f")
            plot(groups, offsets, time, flux_flat, template, summary, out_dir / "oc_grouped.png")
        (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, default=float))
    if not quiet:
        print(f"{name}: k = {k}, tried {tried.to_dict(orient='records')}, category {summary['category']}")
    return groups, summary


def plot(groups, offsets, time, flux_flat, template, summary, path):
    """Left: group Delta chi^2 against offset (a ridge that moves is a timing change).
    Middle: O-C of the groups. Right: transits stacked at the group times."""
    fig, (ax_map, ax_oc, ax_stack) = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1.3, 1.6, 1]})
    period, duration = summary["period"], summary["duration_h"] / 24
    unit, label = (24.0, "hours") if period < 4 else (1.0, "days")
    curves = np.array([np.sqrt(np.clip(c, 0, None)) for c in groups["_curve"]])
    ax_map.imshow(curves, aspect="auto", origin="lower", cmap="magma", interpolation="nearest",
                  extent=[offsets[0] * unit, offsets[-1] * unit, -0.5, len(groups) - 0.5])
    ax_map.set_xlabel(f"Offset from catalogue ephemeris [{label}]")
    ax_map.set_ylabel(f"Group ({summary['k'] or '-'} transits each)")
    ax_map.set_title("sqrt(Delta chi^2) of each group vs offset")

    ok = groups[groups.flag == "ok"]
    other = groups[groups.flag != "ok"]
    ax_oc.errorbar(ok.tc, ok.oc * 24, yerr=ok.offset_err * 24, fmt="o", ms=4, color="#2a6fdb", ecolor="#9db8e8",
                   label=f"ok ({len(ok)} groups)")
    if len(other):
        finite = other[np.isfinite(other.oc)]
        ax_oc.plot(finite.tc, finite.oc * 24, "x", color="0.6", label="not ok")
    if len(ok):
        span = np.r_[ok.oc.values * 24]
        pad = 0.3 * (span.max() - span.min()) + duration * 24
        ax_oc.set_ylim(span.min() - pad, span.max() + pad)
    for _, g in ok.iterrows():
        ax_oc.plot([summary["t0_bkjd"] + period * g.epoch_first, summary["t0_bkjd"] + period * g.epoch_last],
                   [g.oc * 24] * 2, color="#9db8e8", lw=1)
    ax_oc.axhline(0, color="0.6", lw=0.8)
    ax_oc.set_xlabel("Time [BKJD]")
    ax_oc.set_ylabel("O - C [hours]")
    ax_oc.set_title(f"{summary['name']}: group O-C, P = {period:.5f} d, {summary['category']}")
    ax_oc.legend(fontsize=8)

    tc_all = []
    for _, g in ok.iterrows():
        n = np.arange(g.epoch_first, g.epoch_last + 1)
        tc_all.append(summary["t0_bkjd"] + period * n + g.oc)
    tc_all = np.concatenate(tc_all) if tc_all else np.empty(0)
    dt, f = stack_transits(time, flux_flat, tc_all, window=2.5 * duration)
    if dt.size:
        bins = np.linspace(-2.5 * duration, 2.5 * duration, 61)
        idx = np.digitize(dt, bins)
        binned = [np.median(f[idx == i]) if np.any(idx == i) else np.nan for i in range(1, len(bins))]
        ax_stack.plot(dt * 24, (f - 1) * 1e6, ".", ms=1, color="0.75", alpha=0.3)
        ax_stack.plot(0.5 * (bins[1:] + bins[:-1]) * 24, (np.array(binned) - 1) * 1e6, "o", ms=3, color="#2a6fdb")
        depth = np.nanmedian(ok.depth) if len(ok) else 0              # fractional (shape peaks at 1)
        lim = max(4 * depth * 1e6, 3 * np.nanstd(np.array(binned) - 1) * 1e6, 50)
        ax_stack.set_ylim(-lim, 0.6 * lim)
    ax_stack.set_xlabel("Hours from group mid-time")
    ax_stack.set_ylabel("Flux - 1 [ppm]")
    ax_stack.set_title("Stacked at group times (binned)")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def measured_mask(result_dirs, pad=0.05):
    """drop(t) for transits of other planets at their measured times (results/<...>/transit_times.csv),
    for siblings whose TTVs are too large for a mask at their linear ephemeris."""
    centers, halves = [], []
    for d in result_dirs:
        t = pd.read_csv(Path(d) / "transit_times.csv")
        dur = json.loads((Path(d) / "summary.json").read_text())["template"]["duration_hours"] / 24
        tc = t.tc[t.flag.isin(["ok", "shared", "gap_alias", "step"])].dropna().values
        centers.append(tc)
        halves.append(np.full(len(tc), 0.75 * dur + pad))
    centers, halves = np.concatenate(centers), np.concatenate(halves)
    order = np.argsort(centers)
    centers, halves = centers[order], halves[order]

    def drop(time):
        idx = np.clip(np.searchsorted(centers, time), 1, len(centers) - 1)
        return (np.abs(time - centers[idx - 1]) <= halves[idx - 1]) | (np.abs(time - centers[idx]) <= halves[idx])
    return drop


def run(kepoi_name, mask=None, out=None):
    koi = get_koi(kepoi_name)
    period, t0, duration = koi["koi_period"], koi["koi_time0bk"], koi["duration_days"]
    template = template_from_duration(period, duration, (koi["koi_depth"] or 0) * 1e-6)
    groups, summary = run_grouped(kepoi_name, koi["kepid"], period, t0, template.duration, template,
                                  Path(out) if out else ROOT / "results" / kepoi_name / "grouped",
                                  drop=measured_mask(mask) if mask else None)
    print(json.dumps({k: v for k, v in summary.items() if k != "tried"}, indent=2, default=float))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("koi", help="KOI name as in the Exoplanet Archive, e.g. K00157.01")
    parser.add_argument("--mask", nargs="*", default=None,
                        help="result directories of sibling KOIs whose measured transits are cut out")
    parser.add_argument("--out", default=None, help="output directory (default results/<koi>/grouped)")
    args = parser.parse_args()
    run(args.koi, args.mask, args.out)
