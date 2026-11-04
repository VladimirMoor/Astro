"""Kepler planets in TESS: where are the transits compared with the Kepler ephemeris?

    .venv/bin/python scripts/tess_sample.py tess_followup [--workers 4]
    .venv/bin/python scripts/tess_sample.py tess_followup --summarise

For every KOI of a processed sample (results/<name>/, scripts/run_sample.py) with
at least 8 Kepler transits, the best TESS light curve of each sector (SPOC 2-min,
else TESS-SPOC / QLP FFIs) is taken; sectors less than 60 days apart form a
season, averaged onto the coarsest cadence among them, and all transits of a
season are timed together: one common offset from the Kepler linear ephemeris,
searched over +-P/2 (ttv.grouped), after cutting isolated junk cadences
(ttv.lightcurve.spike_mask). Writes <koi>/tess_seasons.csv. A season is used when it
is "ok" and its depth is 0.6-1.7 times the Kepler depth (a weak season otherwise
returns the deepest noise dip within +-P/2); a "single" season (one transit carries
the signal) only when it agrees with the prediction.

The offset is compared with what the Kepler ephemeris allows: the formal
extrapolation error sqrt(t0_err^2 + (n period_err)^2) plus the rms of the Kepler O-C
(TTVs continue). A KOI is flagged "shifted" when a season's offset exceeds 3 times
that and half a transit duration. Writes results/<name>/tess_summary.csv (one row
per KOI and season) and tess_overview.png. Seasons listed in results/<name>/tess_vetoes.csv
(rejected by eye) are not used. Finished KOIs are skipped on rerun.
"""

import argparse
import json
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))


def load_sectors(kic):
    """Best light curve per TESS sector as (sector, author, exptime [s], time [BKJD], flux)."""
    from tess_eclipse_times import CACHE, best_per_sector, search
    from ttv import BKJD_OFFSET, BTJD_OFFSET
    from ttv.lightcurve import _plain
    result = search(kic)
    out = []
    for i in best_per_sector(result):
        item = result[i]
        author, exptime, sector = item.author[0], float(item.exptime[0].value), item.mission[0]
        try:
            lc = item.download(download_dir=str(CACHE), quality_bitmask="default")
        except Exception:
            continue
        for column in ("kspsap_flux", "det_flux"):
            if author == "QLP" and column in lc.colnames:
                lc = lc.select_flux(column)
                break
        lc = lc.remove_nans().normalize()
        time = _plain(lc.time.value)
        if np.nanmedian(time) > 1e6:                     # some HLSPs (CDIPS) store full BJD, not BTJD
            time = time - BTJD_OFFSET
        time = time + BTJD_OFFSET - BKJD_OFFSET
        flux = _plain(lc.flux.value)
        good = np.isfinite(time) & np.isfinite(flux)
        if good.sum() > 100:
            out.append((str(sector).replace("TESS Sector ", ""), author, exptime, time[good], flux[good]))
    return out


def rebin(time, flux, exptime, new_exptime):
    """Average onto a coarser cadence (bins of new_exptime seconds)."""
    if new_exptime <= exptime * 1.01:
        return time, flux
    width = new_exptime / 86400
    idx = np.floor((time - time[0]) / width).astype(int)
    n = np.bincount(idx)
    keep = n >= max(1, int(0.6 * new_exptime / exptime))
    t = np.bincount(idx, time)[keep] / n[keep]
    f = np.bincount(idx, flux)[keep] / n[keep]
    return t, f


def season_timing(target_dir, season_gap=60.0):
    """All sectors of a season together: one common offset of all its transits from the Kepler
    ephemeris (ttv.grouped, +-P/2). Sectors are averaged onto the coarsest cadence among them."""
    from ttv.grouped import measure_grouped
    from ttv.lightcurve import flatten, gap_edge_mask, spike_mask
    from ttv.model import TransitTemplate
    target_dir = Path(target_dir)
    s = json.loads((target_dir / "summary.json").read_text())
    P, t0, tp = s["period"], s["t0_bkjd"], s["template"]
    dur = tp["duration_hours"] / 24
    sectors = load_sectors(s["kic"])
    sectors.sort(key=lambda x: x[3][0])
    seasons, current = [], []
    for sec in sectors:
        if current and sec[3][0] - current[-1][3][-1] > season_gap:
            seasons.append(current)
            current = []
        current.append(sec)
    if current:
        seasons.append(current)
    rows = []
    for season in seasons:
        # at least 10-min bins: transits last hours, and the +-P/2 search grid follows the cadence
        exptime = max(max(x[2] for x in season), MIN_CADENCE_S)
        ts, fs = [], []
        for _, _, e, t, f in season:
            t, f = rebin(t, f, e, exptime)
            ts.append(t)
            fs.append(f)
        time, flux = np.concatenate(ts), np.concatenate(fs)
        cad = exptime / 86400
        flux_flat = flatten(time, flux, window_days=max(1.0, 4 * dur), cadence=cad)
        # junk cadences: a lone point at -50% would pass as a deep transit or break the baseline of a real one
        spikes = spike_mask(flux, tp["depth_ppm"] * 1e-6)
        keep = ~gap_edge_mask(time) & ~spikes
        time, flux, flux_flat = time[keep], flux[keep], flux_flat[keep]
        template = TransitTemplate(P, tp["rp"], tp["a"], tp["b"], exp_time=cad)
        n_first = int(np.ceil((time.min() - t0) / P - 0.5))
        n_last = int(np.floor((time.max() - t0) / P + 0.5))
        groups, _, _, _ = measure_grouped(time, flux, flux_flat, template, P, t0, template.duration,
                                          sizes=(n_last - n_first + 1,), min_groups=1, min_frac_ok=0.0, cadence=cad)
        if groups.empty:                                   # no transit epoch with data in this season
            continue
        for g in groups.drop(columns="_curve").to_dict(orient="records"):
            g.update(n_spikes=int(spikes.sum()), sectors=",".join(x[0] for x in season), authors=",".join(x[1] for x in season),
                     exptime=exptime, tc=t0 + P * g["epoch"] + g["offset"])
            rows.append(g)
    out = pd.DataFrame(rows)
    out.to_csv(target_dir / "tess_seasons.csv", index=False, float_format="%.6f")
    return out


def work(target_dir):
    try:
        out = season_timing(target_dir)
        return target_dir, len(out), None
    except Exception as exc:
        (Path(target_dir) / "tess_error.txt").write_text(traceback.format_exc())
        return target_dir, 0, f"{type(exc).__name__}: {exc}"[:200]


def targets(out_root):
    d = pd.read_json(out_root / "summary.jsonl", lines=True).drop_duplicates("kepoi_name", keep="last")
    d = d[(d.status == "done") & (d.n_ok >= 8)]
    return [out_root / k for k in d.kepoi_name]


DEPTH_RATIO = (0.6, 1.7)
MIN_CADENCE_S = 600.0


def summarise(out_root, season_gap=60.0):
    # seasons rejected by eye: results/<name>/tess_vetoes.csv with kepoi_name, sectors, reason
    vetoes = set()
    if (out_root / "tess_vetoes.csv").exists():
        v = pd.read_csv(out_root / "tess_vetoes.csv", dtype=str)
        vetoes = set(zip(v.kepoi_name, v.sectors))
    rows = []
    for t in targets(out_root):
        path = t / "tess_seasons.csv"
        if not path.exists() or path.stat().st_size < 5:
            continue
        sec = pd.read_csv(path)
        if sec.empty:
            continue
        s = json.loads((t / "summary.json").read_text())
        P, t0, dur = s["period"], s["t0_bkjd"], s["template"]["duration_hours"] / 24
        rms_oc = (s.get("oc_rms_hours") or 0) / 24
        sec = sec.sort_values("tc").reset_index(drop=True)
        sec["season"] = np.arange(len(sec))
        kepler_depth = s["template"]["depth_ppm"] * 1e-6
        sec["depth_ratio"] = sec.depth / kepler_depth
        # a weak TESS season picks the deepest noise dip within +-P/2: accept a season only if its
        # depth matches the Kepler transit. "single" (one transit carries the signal) happens with
        # real transits when the others are half in gaps, but in a review of the first run every
        # "single" season far from the prediction was a baseline ramp or junk cadence next to a
        # real transit at the predicted time: such a season may confirm the ephemeris, not a shift
        sec["usable"] = sec.flag.isin(["ok", "single"]) & sec.depth_ratio.between(*DEPTH_RATIO)
        sec.loc[[(t.name, str(x)) in vetoes for x in sec.sectors], "usable"] = False
        for season, g in sec.groupby("season"):
            n_mid = float(np.mean(g.epoch))
            pred_err = np.sqrt(s["t0_err"] ** 2 + (n_mid * s["period_err"]) ** 2 + rms_oc**2)
            near = np.abs(g.offset) <= max(0.5 * dur, 3 * pred_err)
            ok = g[g.usable & ((g.flag == "ok") | near)]
            row = {"kepoi_name": t.name, "kic": s["kic"], "period": P, "duration_h": dur * 24, "season": season,
                   "flag": g.flag.iloc[0], "depth_ratio": float(g.depth_ratio.iloc[0]),
                   "sectors": g.sectors.iloc[0], "n_sectors": len(str(g.sectors.iloc[0]).split(",")),
                   "n_ok": len(ok), "epoch": n_mid, "bkjd": t0 + P * n_mid, "pred_err_h": pred_err * 24,
                   "kepler_oc_rms_h": rms_oc * 24}
            if len(ok):
                w = 1 / ok.offset_err**2
                off = float(np.sum(w * ok.offset) / np.sum(w))
                err = float(1 / np.sqrt(np.sum(w)))
                row.update(offset_h=off * 24, offset_err_h=err * 24, dchi2=float(ok.dchi2.sum()),
                           spread_h=float(np.ptp(ok.offset) * 24) if len(ok) > 1 else 0.0,
                           signif=abs(off) / np.hypot(err, pred_err),
                           offset_dur=abs(off) / dur)
            rows.append(row)
    res = pd.DataFrame(rows)
    if res.empty:
        print("nothing timed yet")
        return res
    res["shifted"] = (res.signif > 3) & (res.offset_dur > 0.5)
    res["significant"] = res.signif > 5
    res.to_csv(out_root / "tess_summary.csv", index=False)
    per_koi = res.groupby("kepoi_name").agg(n_seasons=("season", "size"), n_ok=("n_ok", "sum"),
                                            max_signif=("signif", "max"), max_offset_h=("offset_h", lambda x: x.abs().max()),
                                            shifted=("shifted", "any"), significant=("significant", "any"))
    print(f"{len(per_koi)} KOIs with TESS data, {int((per_koi.n_ok > 0).sum())} detected in TESS, "
          f"{int(per_koi.shifted.sum())} shifted by more than half a duration, {int(per_koi.significant.sum())} at > 5 sigma")
    pd.set_option("display.width", 220)
    sh = res[res.kepoi_name.isin(per_koi.index[per_koi.shifted | per_koi.significant])]
    print(sh[["kepoi_name", "period", "duration_h", "sectors", "flag", "depth_ratio", "n_ok", "offset_h", "offset_err_h",
              "pred_err_h", "kepler_oc_rms_h", "signif", "dchi2"]].round(2).to_string(index=False))
    plot(res, out_root)
    return res


def plot(res, out_root):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = res[res.n_ok > 0]
    fig, ax = plt.subplots(figsize=(8, 5.5))
    err = np.hypot(ok.offset_err_h, ok.pred_err_h)
    ax.scatter(err, ok.offset_h.abs(), s=12, c=np.where(ok.shifted, "#d1495b", "#2a6fdb"))
    x = np.geomspace(max(err.min(), 1e-3), err.max() * 2, 50)
    ax.plot(x, 3 * x, color="0.5", ls="--", label="3 sigma")
    for _, r in ok[ok.shifted].iterrows():
        ax.annotate(r.kepoi_name, (np.hypot(r.offset_err_h, r.pred_err_h), abs(r.offset_h)), fontsize=7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Expected scatter: TESS error (+) Kepler extrapolation [h]")
    ax.set_ylabel("|TESS offset from Kepler ephemeris| [h]")
    ax.set_title("Kepler planets and candidates in TESS (one point per season)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_root / "tess_overview.png", dpi=140)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("name")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--summarise", action="store_true")
    args = parser.parse_args()
    out_root = ROOT / "results" / args.name
    if not args.summarise:
        todo = [t for t in targets(out_root) if not (t / "tess_seasons.csv").exists()]
        print(f"{len(todo)} KOIs to time in TESS", flush=True)
        with ProcessPoolExecutor(args.workers) as pool:
            futures = [pool.submit(work, str(t)) for t in todo]
            for i, fut in enumerate(as_completed(futures), 1):
                t, n, err = fut.result()
                print(f"[{i}/{len(todo)}] {Path(t).name}: {n} sectors" + (f"  ERROR {err}" if err else ""), flush=True)
    summarise(out_root)


if __name__ == "__main__":
    main()
