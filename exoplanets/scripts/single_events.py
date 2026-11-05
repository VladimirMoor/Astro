"""Stage 3: single transit-like events and variable-period chains, star by star.

    .venv/bin/python scripts/single_events.py cbp              # circumbinary-planet controls
    .venv/bin/python scripts/single_events.py samples/<list>.csv --name <name> [--workers 2] [--veto <csv>]

A target list has columns name, kic and optionally eb (1: mask the eclipses from the
Villanova catalogue, centred on the data: ttv.eclipses.eclipse_mask_from_data). Per star (ttv.single_events.find_events,
ttv.chains.link_events) writes results/single_events/<name>/<star>/events.csv,
chains.csv, summary.json and events.png; a summary line per star goes to
results/single_events/<name>/summary.jsonl (finished stars are skipped on rerun).
--veto: intervals (columns start, end; BKJD) of spacecraft systematics found in many stars at once
(scripts/common_mode.py); events inside them are flagged "common" and kept out of chains, unless
their S/N is at least VETO_MAX_SNR (a 13 000 ppm transit of Kepler-16 b at S/N 106 falls in one).
"""

import argparse
import json
import signal
import sys
import time as time_mod
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

# Circumbinary planets found in Kepler data: host KIC, planet periods (days), from the discovery papers
CBP = [
    ("Kepler-16", 12644769, (228.8,)), ("Kepler-34", 8572936, (288.8,)), ("Kepler-35", 9837578, (131.4,)),
    ("Kepler-38", 6762829, (105.6,)), ("Kepler-47", 10020423, (49.5, 187.4, 303.2)), ("Kepler-64", 4862625, (138.5,)),
    ("Kepler-413", 12351927, (66.3,)), ("Kepler-453", 9632895, (240.5,)), ("Kepler-1647", 5473556, (1107.6,)),
    ("Kepler-1661", 6504534, (175.1,)),
]


def run_star(name, kic, eb, out_dir, veto=None):
    from ttv.chains import link_events
    from ttv.eclipses import eclipse_mask_from_data, villanova_ephemeris
    from ttv.lightcurve import flatten, load_kepler
    from ttv.single_events import find_events
    out_dir.mkdir(parents=True, exist_ok=True)
    for attempt in range(4):              # MAST name resolution fails in bursts: wait and retry
        try:
            lc = load_kepler(kic, keep_fits=False)   # the stitched cache is all a rerun needs
            break
        except OSError:                   # requests.ConnectionError and urllib URLError are OSErrors
            if attempt == 3:
                raise
            time_mod.sleep(60 * (attempt + 1))
    time, flux = lc["time"], lc["flux"]
    flat = flatten(time, flux, window_days=1.0)
    mask = None
    if eb:
        eph = villanova_ephemeris(kic)
        mask = eclipse_mask_from_data(time, flux, eph)
    events, n_bumps, series = find_events(time, flux, flat, mask=mask, return_series=True)
    if veto is not None and len(events):
        t = np.where(np.isfinite(events.tc), events.tc, events.t0_coarse)
        common = np.any((t[:, None] >= veto[0]) & (t[:, None] < veto[1]), axis=1) & (events.snr < VETO_MAX_SNR)
        events.loc[common, "flag"] = "common"
    chains = link_events(events, time=time if mask is None else time[~mask], snr_series=series) if len(events) else pd.DataFrame()
    events.to_csv(out_dir / "events.csv", index=False, float_format="%.6f")
    chains.to_csv(out_dir / "chains.csv", index=False, float_format="%.6f")
    ok = events[events.flag == "ok"] if len(events) else events
    summary = {"name": name, "kic": int(kic), "eb": bool(eb), "n_points": int(len(time)),
               "masked_frac": float(mask.mean()) if mask is not None else 0.0,
               "n_events": int(len(events)), "n_ok": int(len(ok)), "n_bumps": int(n_bumps),
               "n_step": int((events.flag == "step").sum()) if len(events) else 0,
               "n_chains": int(len(chains)),
               "best_chain": ({k: (v if not isinstance(v, (np.floating, np.integer)) else v.item())
                               for k, v in chains.iloc[0].items()} if len(chains) else None)}
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    plot(name, time, flux, mask, events, chains, out_dir)
    return summary


def plot(name, time, flux, mask, events, chains, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(14, 6), gridspec_kw={"height_ratios": [2, 1]})
    m = np.ones(len(time), dtype=bool) if mask is None else ~mask
    ax[0].plot(time[m], flux[m], ",", color="gray")
    if len(events):
        for flag, color in (("ok", "red"), ("step", "blue"), ("outlier", "purple"), ("weak", "orange"),
                            ("low_coverage", "green"), ("common", "gray")):
            e = events[events.flag == flag]
            t = np.where(np.isfinite(e.tc), e.tc, e.t0_coarse)
            ax[0].plot(t, np.interp(t, time[m], flux[m]) - 0.002, "^", color=color, ms=5, label=f"{flag} ({len(e)})")
        ok = events[events.flag == "ok"]
        ax[1].scatter(ok.tc, ok.depth_ppm, s=4 * ok.snr, c=ok.duration_h, cmap="viridis")
        ax[1].set_ylabel("depth [ppm] (colour: duration)")
    for _, c in chains.head(3).iterrows():
        for t in str(c.tc).split():
            ax[1].axvline(float(t), lw=0.6, color="red", alpha=0.6)
    lo, hi = np.percentile(flux[m], [0.5, 99.9])
    ax[0].set_ylim(lo - 0.004, hi + 0.002)
    ax[0].legend(fontsize=7, loc="lower left")
    ax[0].set_title(name + (f"   best chain: P = {chains.iloc[0].period:.1f} d, {chains.iloc[0].n_events} events" if len(chains) else ""))
    ax[1].set_xlabel("BKJD")
    fig.tight_layout()
    fig.savefig(out_dir / "events.png", dpi=90)
    plt.close(fig)


VETO_MAX_SNR = 50.0       # common-mode dips this strong are rare: 7 of 338 events in vetoed bins, 434 of 5838 elsewhere
STAR_TIMEOUT = 1800      # s per star: a MAST download can hang on an open socket for hours (retries included)


def _timeout(signum, frame):
    raise TimeoutError(f"star took longer than {STAR_TIMEOUT} s")


def work(args):
    name, kic, eb, out_dir, veto = args
    signal.signal(signal.SIGALRM, _timeout)
    signal.alarm(STAR_TIMEOUT)
    try:
        return run_star(name, kic, eb, out_dir, veto), None
    except Exception as exc:
        return {"name": name, "kic": int(kic), "status": "error"}, traceback.format_exc()[-600:]
    finally:
        signal.alarm(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("targets", help="'cbp' or a CSV with name, kic[, eb]")
    ap.add_argument("--name")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--veto", help="CSV of common-mode intervals (start, end) to flag events in")
    args = ap.parse_args()
    if args.targets == "cbp":
        targets = pd.DataFrame([{"name": n, "kic": k, "eb": 1, "planet_periods": p} for n, k, p in CBP])
        name = args.name or "cbp"
    else:
        targets = pd.read_csv(args.targets)
        name = args.name or Path(args.targets).stem
    if "eb" not in targets:
        targets["eb"] = 0
    root = ROOT / "results" / "single_events" / name
    root.mkdir(parents=True, exist_ok=True)
    done = set()
    log = root / "summary.jsonl"
    if log.exists():
        done = {json.loads(line)["name"] for line in log.read_text().splitlines() if '"status": "error"' not in line}
    veto = None
    if args.veto:
        v = pd.read_csv(args.veto)
        veto = (v.start.values, v.end.values)
    todo = [(r["name"], int(r["kic"]), bool(r["eb"]), root / str(r["name"]), veto)
            for _, r in targets.iterrows() if r["name"] not in done]
    print(f"{len(todo)} stars to search ({len(done)} done)")
    with ProcessPoolExecutor(max_workers=args.workers) as pool, log.open("a") as fh:
        futures = [pool.submit(work, t) for t in todo]
        for i, fut in enumerate(as_completed(futures), 1):
            summary, err = fut.result()
            fh.write(json.dumps(summary, default=float) + "\n")
            fh.flush()
            b = summary.get("best_chain") or {}
            print(f"[{i}/{len(todo)}] {summary['name']}: {summary.get('n_ok', '?')} events, {summary.get('n_bumps', '?')} bumps, "
                  f"best chain P={b.get('period', float('nan')):.1f} d n={b.get('n_events', 0)}" + (f"\n{err}" if err else ""), flush=True)
    if args.targets == "cbp":
        compare_cbp(root)


def compare_cbp(root):
    """For each control: chains whose period is within 10% of a known planet's."""
    rows = []
    for n, k, periods in CBP:
        path = root / n / "chains.csv"
        chains = pd.read_csv(path) if path.exists() and path.stat().st_size > 2 else pd.DataFrame()
        ev = pd.read_csv(root / n / "events.csv") if (root / n / "events.csv").exists() else pd.DataFrame()
        for p in periods:
            match = chains[np.abs(chains.period / p - 1) < 0.1] if len(chains) else chains
            rows.append({"system": n, "planet_period": p, "n_ok_events": int((ev.flag == "ok").sum()) if len(ev) else 0,
                         "found": bool(len(match)), "chain_period": float(match.period.iloc[0]) if len(match) else np.nan,
                         "chain_events": int(match.n_events.iloc[0]) if len(match) else 0,
                         "chain_oc_max_h": float(match.oc_max_d.iloc[0] * 24) if len(match) else np.nan,
                         "depth_ppm": float(match.depth_ppm.iloc[0]) if len(match) else np.nan})
    res = pd.DataFrame(rows)
    res.to_csv(root / "cbp_recovery.csv", index=False)
    print(res.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
