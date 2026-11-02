"""Measure individual transit times of a KOI and build its O-C diagram.

    .venv/bin/python scripts/measure_oc.py K00142.01

Writes results/<koi>/transit_times.csv, summary.json and oc.png.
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
from ttv.lightcurve import flatten, load_kepler
from ttv.model import TransitTemplate
from ttv.oc import fit_linear_ephemeris, o_minus_c
from ttv.timing import measure_transit_times, stack_transits


def run(kepoi_name, search_halfwidth=None):
    koi = get_koi(kepoi_name)
    period, t0, duration = koi["koi_period"], koi["koi_time0bk"], koi["duration_days"]
    print(f"{kepoi_name} ({koi['kepler_name'] or 'no Kepler name'}), KIC {koi['kepid']}: "
          f"P = {period:.6f} d, T0 = {t0:.4f} BKJD, duration = {duration * 24:.2f} h")

    lc = load_kepler(koi["kepid"])
    time, flux = lc["time"], lc["flux"]
    flux_flat = flatten(time, flux, window_days=max(1.0, 4 * duration))
    print(f"{len(time)} long-cadence points, BKJD {time.min():.1f} - {time.max():.1f}")

    template = TransitTemplate(period, koi["koi_ror"], koi["koi_dor"], koi["koi_impact"])

    # Pass 1: KOI template and ephemeris. Pass 2: template refit on transits stacked at their
    # measured times (folding on a linear ephemeris would smear a TTV planet), new ephemeris.
    for pass_no in (1, 2):
        times = measure_transit_times(time, flux, flux_flat, template, period, t0, duration,
                                      search_halfwidth=search_halfwidth)
        good = times[times.flag == "ok"]
        t0, period, t0_err, period_err = fit_linear_ephemeris(
            good.epoch.values, good.tc.values, good.tc_err.values)
        if pass_no == 1:
            dt, f = stack_transits(time, flux_flat, good.tc.values, window=2 * duration)
            template = TransitTemplate.fit(dt, f, template)
            duration = template.duration
            print(f"pass 1: {len(good)} transits; refit template: rp={template.rp:.4f} "
                  f"a={template.a:.2f} b={template.b:.3f}, duration {duration * 24:.2f} h")

    times["oc"] = o_minus_c(times.epoch, times.tc, t0, period)
    good = times[times.flag == "ok"]
    oc = good.oc.values
    chi2_linear = np.sum((oc / good.tc_err.values) ** 2)
    summary = {
        "koi": kepoi_name,
        "kepler_name": koi["kepler_name"],
        "kic": koi["kepid"],
        "t0_bkjd": t0, "t0_err": t0_err,
        "period": period, "period_err": period_err,
        "n_transits_ok": int(len(good)),
        "flags": times.flag.value_counts().to_dict(),
        "oc_amplitude_hours": float((oc.max() - oc.min()) / 2 * 24),
        "oc_rms_hours": float(np.std(oc) * 24),
        "median_tc_err_minutes": float(np.median(good.tc_err) * 1440),
        "chi2_linear_per_dof": float(chi2_linear / (len(good) - 2)),
        "search_halfwidth_days": float(min(search_halfwidth or 0.45 * period, 0.45 * period)),
        "template": {"rp": template.rp, "a": template.a, "b": template.b,
                     "duration_hours": duration * 24, "depth_ppm": template.depth * 1e6},
    }
    print(json.dumps(summary, indent=2))

    out = ROOT / "results" / kepoi_name
    out.mkdir(parents=True, exist_ok=True)
    times.to_csv(out / "transit_times.csv", index=False, float_format="%.6f")
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    plot(times, time, flux_flat, template, summary, out / "oc.png")
    return times, summary


def plot(times, time, flux_flat, template, summary, path):
    good = times[times.flag == "ok"]
    fig, (ax_oc, ax_stack) = plt.subplots(1, 2, figsize=(13, 4.5), gridspec_kw={"width_ratios": [2.2, 1]})

    ax_oc.errorbar(good.tc, good.oc * 24, yerr=good.tc_err * 24, fmt="o", ms=3, color="#2a6fdb",
                   ecolor="#9db8e8", elinewidth=1, label=f"measured ({len(good)} transits)")
    ax_oc.axhline(0, color="0.6", lw=0.8)
    ax_oc.set_xlabel("Time [BKJD = BJD_TDB - 2454833]")
    ax_oc.set_ylabel("O - C [hours]")
    name = summary["kepler_name"] or summary["koi"]
    ax_oc.set_title(f"{name} ({summary['koi']}): O-C against best linear ephemeris, "
                    f"P = {summary['period']:.5f} d")
    ax_oc.legend(loc="best", fontsize=9)

    dt, f = stack_transits(time, flux_flat, good.tc.values, window=2.5 * template.duration)
    order = np.argsort(dt)
    ax_stack.plot(dt * 24, (f - 1) * 1e6, ".", ms=1.5, color="0.65", alpha=0.5)
    model_dt = np.linspace(dt.min(), dt.max(), 1000)
    ax_stack.plot(model_dt * 24, (template(model_dt) - 1) * 1e6, color="#d1495b", lw=1.5, label="template")
    ax_stack.set_xlabel("Hours from measured mid-transit")
    ax_stack.set_ylabel("Flux - 1 [ppm]")
    ax_stack.set_title("Transits stacked at measured times")
    ax_stack.legend(loc="lower right", fontsize=9)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("koi", help="KOI name as in the Exoplanet Archive, e.g. K00142.01")
    parser.add_argument("--search-halfwidth", type=float, default=None,
                        help="half-width of the per-transit search window, days (default and maximum 0.45 P)")
    args = parser.parse_args()
    run(args.koi, args.search_halfwidth)
