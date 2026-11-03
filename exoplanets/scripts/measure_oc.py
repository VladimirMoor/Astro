"""Measure individual transit times of a KOI and build its O-C diagram.

    .venv/bin/python scripts/measure_oc.py K00142.01

Writes results/<koi>/transit_times.csv, summary.json and oc.png.
`run_target` is also used by scripts for targets that are not KOIs.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.koi import get_koi
from ttv.lightcurve import flatten, gap_edge_mask, load_kepler
from ttv.model import TransitTemplate, template_from_duration
from ttv.oc import fit_linear_ephemeris, o_minus_c
from ttv.timing import dip_significance, measure_transit_times, stack_transits


def run_target(name, kic, period, t0, duration, template, out_dir,
               search_halfwidth=None, drop=None, reference=None, title=None, min_transits_for_refit=6,
               shared=None):
    """Two-pass timing of one planet.

    drop: function(time) -> bool mask of points to remove after flattening
          (e.g. eclipses of a binary host).
    reference: optional array of published mid-times [BKJD] to overplot.
    shared: optional (times, tolerances) of events already claimed by other KOIs
            on the same star; matching transits are flagged "shared" and left out.
    """
    lc = load_kepler(kic)
    time, flux = lc["time"], lc["flux"]
    flux_flat = flatten(time, flux, window_days=max(1.0, 4 * duration))
    keep = ~gap_edge_mask(time)
    if drop is not None:
        keep &= ~drop(time)
    time, flux, flux_flat = time[keep], flux[keep], flux_flat[keep]
    print(f"{name}: {len(time)} long-cadence points, BKJD {time.min():.1f} - {time.max():.1f}")

    # Pass 1: initial template and ephemeris. Pass 2: template refit on transits stacked at their
    # measured times (folding on a linear ephemeris would smear a TTV planet), new ephemeris.
    for pass_no in (1, 2):
        times = measure_transit_times(time, flux, flux_flat, template, period, t0, duration,
                                      search_halfwidth=search_halfwidth)
        if shared is not None and len(shared[0]):
            dist = np.abs(times.tc.values[:, None] - shared[0][None, :])
            hit = np.any(dist <= shared[1][None, :], axis=1)
            times.loc[hit & (times.flag == "ok").values, "flag"] = "shared"
        good = times[times.flag == "ok"]
        if len(good) >= 2:
            t0, period, t0_err, period_err = fit_linear_ephemeris(
                good.epoch.values, good.tc.values, good.tc_err.values)
        else:                                   # nothing to fit: keep the catalogue ephemeris
            t0_err = period_err = np.nan
        if pass_no == 1:
            if len(good) < min_transits_for_refit:
                print(f"pass 1: {len(good)} transits, too few to refit the template; keeping the initial one")
                continue
            dt, f = stack_transits(time, flux_flat, good.tc.values, window=2 * duration)
            template = TransitTemplate.fit(dt, f, template)
            duration = template.duration
            print(f"pass 1: {len(good)} transits; refit template: rp={template.rp:.4f} "
                  f"a={template.a:.2f} b={template.b:.3f}, duration {duration * 24:.2f} h")

    # Flagging second events changes which transits are "ok"; an ephemeris fitted to a mix of
    # two events is tilted, which makes both levels drift, so refit and flag again until stable.
    # The refit is kept only if it makes the O-C of the remaining transits tighter: with two
    # near-equal eclipses it can also lock onto a period between them (a saw-tooth O-C).
    def spread(t0_, period_, rows):
        oc_ = o_minus_c(rows.epoch, rows.tc, t0_, period_)
        return np.median(np.abs(oc_ - np.median(oc_)))

    for _ in range(4):
        times["oc"] = o_minus_c(times.epoch, times.tc, t0, period)
        n_ok = int((times.flag == "ok").sum())
        flag_displaced(times, time, flux, template, t0, period, duration)
        good = times[times.flag == "ok"]
        if len(good) == n_ok or len(good) < 3:
            break
        new = fit_linear_ephemeris(good.epoch.values, good.tc.values, good.tc_err.values)
        if spread(new[0], new[1], good) >= spread(t0, period, good):
            break
        t0, period, t0_err, period_err = new
    times["oc"] = o_minus_c(times.epoch, times.tc, t0, period)
    good = times[times.flag == "ok"]
    oc = good.oc.values if len(good) else np.array([np.nan])
    chi2_linear = np.sum((good.oc.values / good.tc_err.values) ** 2)
    summary = {
        "name": name,
        "kic": kic,
        "t0_bkjd": t0, "t0_err": t0_err,
        "period": period, "period_err": period_err,
        "n_transits_ok": int(len(good)),
        "flags": times.flag.value_counts().to_dict(),
        "oc_amplitude_hours": float((oc.max() - oc.min()) / 2 * 24),
        "oc_rms_hours": float(np.std(oc) * 24),
        "median_tc_err_minutes": float(np.median(good.tc_err) * 1440),
        "chi2_linear_per_dof": float(chi2_linear / max(len(good) - 2, 1)),
        "search_halfwidth_days": float(min(search_halfwidth or 0.5 * period, 0.5 * period)),
        "template": {"rp": template.rp, "a": template.a, "b": template.b,
                     "duration_hours": duration * 24, "depth_ppm": template.depth * 1e6},
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    times.to_csv(out_dir / "transit_times.csv", index=False, float_format="%.6f")
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    plot(times, time, flux_flat, template, summary, out_dir / "oc.png", reference, title or name,
         show_weak=reference is not None)
    return times, summary


def flag_displaced(times, time, flux, template, t0, period, duration, scales=(5, 25)):
    """Check every transit that sits far from its neighbouring epochs.

    The expected position is the linear ephemeris plus the O-C of the
    neighbouring transits, n on each side for each n in `scales`: the
    neighbour value nearest to their median, so that with two interleaved
    levels (both eclipses of a binary) it is one of the levels and not the
    midpoint between them. The short scale follows a smooth TTV and catches
    lone transits; the long one catches a block of epochs at another level
    (the deeper of two similar eclipses changing from quarter to quarter).
    Transits at the main level of the whole series (the catalogue event) are
    left alone: next to a run of picks of the other eclipse their neighbours
    would point to the wrong level. For a transit away from the main level and
    more than two durations from the expected position:
    - no data at the expected position: the real transit fell in a gap and the
      +-P/2 window returned some other dip -> "gap_alias";
    - a significant dip also at the expected position: the window holds two
      events (primary and secondary eclipse of a binary, a sibling) and the
      deeper one won -> "second_event";
    - data without a dip at the expected position: the transit really moved.
      It stays "ok" and is marked in the `displaced` column: this is what the
      project is looking for.
    """
    times["displaced"] = False
    cadence = np.median(np.diff(time))
    ok = times[times.flag == "ok"].sort_values("epoch")
    if len(ok) < 6:
        return
    oc = ok.oc.values
    main_level = np.percentile(oc, 50, method="nearest")

    def covered(t):
        return np.sum(np.abs(time - t) <= 0.5 * duration) >= 0.5 * duration / cadence

    def dip_at(t, row):
        shape = lambda dt: (1.0 - template(dt, row.stretch)) / template.depth
        dchi2, depth = dip_significance(time, flux, shape, t, row.stretch * duration)
        return dchi2 >= 25 and depth > 0

    for k, (i, row) in enumerate(ok.iterrows()):
        if abs(row.oc - main_level) <= 2 * duration:
            continue                        # on the catalogue event: never the "other" one
        for n, scale in enumerate(scales):
            neighbours = np.r_[oc[max(k - scale, 0):k], oc[k + 1:k + 1 + scale]]
            expected_oc = np.percentile(neighbours, 50, method="nearest")
            if abs(row.oc - expected_oc) <= 2 * duration:
                continue
            t_exp = t0 + period * row.epoch + expected_oc
            if covered(t_exp) and dip_at(t_exp, row):
                times.loc[i, ["flag", "displaced"]] = ["second_event", False]
                break
            if n == 0 and not covered(t_exp):
                times.loc[i, "flag"] = "gap_alias"
                break
            if n == 0:
                times.loc[i, "displaced"] = True      # a candidate shift, unless the long scale finds a dip


def plot(times,time, flux_flat, template, summary, path, reference=None, title=None, show_weak=False):
    good = times[times.flag == "ok"]
    fig, (ax_oc, ax_stack) = plt.subplots(1, 2, figsize=(13, 4.5), gridspec_kw={"width_ratios": [2.2, 1]})

    unit = 24.0 if summary["oc_amplitude_hours"] < 48 else 1.0
    label_unit = "hours" if unit == 24.0 else "days"
    if reference is not None:
        ref = np.asarray(reference)
        ref_epoch = np.round((ref - summary["t0_bkjd"]) / summary["period"])
        ref_oc = ref - (summary["t0_bkjd"] + summary["period"] * ref_epoch)
        ax_oc.plot(ref, ref_oc * unit, "s", ms=10, mfc="none", mec="#d1495b", mew=1.5,
                   label=f"published ({len(ref)} transits)")
    if show_weak:
        weak = times[times.flag == "weak"]
        ax_oc.plot(weak.tc, weak.oc * unit, "o", ms=5, mfc="none", mec="#9db8e8",
                   label="best candidate in window, below threshold")
    ax_oc.errorbar(good.tc, good.oc * unit, yerr=good.tc_err * unit, fmt="o", ms=3, color="#2a6fdb",
                   ecolor="#9db8e8", elinewidth=1, label=f"measured ({len(good)} transits)")
    if show_weak:
        # keep the scale set by real transits; noise candidates far off the ephemeris fall outside
        shown = np.concatenate([good.oc.values, ref_oc if reference is not None else []]) * unit
        pad = 0.3 * (shown.max() - shown.min()) + 1e-3
        ax_oc.set_ylim(shown.min() - pad, shown.max() + pad)
    ax_oc.axhline(0, color="0.6", lw=0.8)
    ax_oc.set_xlabel("Time [BKJD = BJD_TDB - 2454833]")
    ax_oc.set_ylabel(f"O - C [{label_unit}]")
    ax_oc.set_title(f"{title}: O-C against best linear ephemeris, P = {summary['period']:.5f} d")
    ax_oc.legend(loc="best", fontsize=9)

    dt, f = stack_transits(time, flux_flat, good.tc.values, window=2.5 * template.duration)
    ax_stack.plot(dt * 24, (f - 1) * 1e6, ".", ms=1.5, color="0.65", alpha=0.5)
    model_dt = np.linspace(-2.5 * template.duration, 2.5 * template.duration, 1000)
    ax_stack.plot(model_dt * 24, (template(model_dt) - 1) * 1e6, color="#d1495b", lw=1.5, label="template")
    ax_stack.set_xlabel("Hours from measured mid-transit")
    ax_stack.set_ylabel("Flux - 1 [ppm]")
    ax_stack.set_title("Transits stacked at measured times")
    ax_stack.legend(loc="lower right", fontsize=9)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run(kepoi_name, search_halfwidth=None):
    koi = get_koi(kepoi_name)
    period, t0, duration = koi["koi_period"], koi["koi_time0bk"], koi["duration_days"]
    print(f"{kepoi_name} ({koi['kepler_name'] or 'no Kepler name'}), KIC {koi['kepid']}: "
          f"P = {period:.6f} d, T0 = {t0:.4f} BKJD, duration = {duration * 24:.2f} h")
    template = template_from_duration(period, duration, (koi["koi_depth"] or 0) * 1e-6)
    title = f"{koi['kepler_name']} ({kepoi_name})" if koi["kepler_name"] else kepoi_name
    times, summary = run_target(kepoi_name, koi["kepid"], period, t0, duration, template,
                                ROOT / "results" / kepoi_name, search_halfwidth, title=title)
    print(json.dumps(summary, indent=2))
    return times, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("koi", help="KOI name as in the Exoplanet Archive, e.g. K00142.01")
    parser.add_argument("--search-halfwidth", type=float, default=None,
                        help="half-width of the per-transit search window, days (default and maximum P/2)")
    args = parser.parse_args()
    run(args.koi, args.search_halfwidth)
