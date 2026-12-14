"""Check the Gaia DR4 transit candidates (gaia_exoplanet_candidates, solution_type '...planetary transit')
with TESS light curves.

    .venv/bin/python scripts/gaia_troi_tess.py run [--workers 6] [--limit N]   # unknown candidates + controls
    .venv/bin/python scripts/gaia_troi_tess.py summary

Input: results/gaia_dr4/transit_candidates/troi_all.csv (all Gaia transit candidates with the
vari_planetary_transit parameters) and troi_unknown_xmatch.csv (the ones without a known system,
matched to TOIs and confirmed planets). Controls: 40 candidates that Gaia matched to a known planet,
G 12-14.5, to measure how often the test recovers a real transit.

Per star: TESS light curves within 3" (lightkurve; one per sector, SPOC 2-min first, then TESS-SPOC,
QLP), normalised, outliers above +4 sigma cut, flattened with a 1-d window (3x the Gaia duration if
longer), binned to 10 min. Gaia's period (precision ~1e-4 d over a 5-yr baseline) cannot be
extrapolated to TESS with a fixed phase, so the phase is free: a box search (astropy BLS) over the
Gaia period +-0.3% and its aliases x1/3, x1/2, x2, x3, durations 0.5-1.5x the Gaia duration (at least
0.5 h). The best of these gives the TESS depth at the Gaia period and its error (white noise of the
binned light curve). Expected depth: 1 - 10^(-0.4 mmag/1000) of the Gaia transit depth.
Also a free BLS over 0.3-30 d for what TESS itself sees.

Verdict:
  seen      SNR >= 7 at the Gaia period or an alias and depth >= 0.3x expected
  not_seen  the expected depth would be >= 7 sigma, but the measured one is < 0.3x expected
  weak      anything else with data (too noisy, or a shallower signal)
  no_data   no TESS light curve

Writes results/gaia_dr4/transit_candidates/tess/<source_id>.json and tess_check.csv. The downloaded
light curves are deleted after each star (data/tess_troi/ is a scratch cache).
"""
import argparse
import json
import shutil
import sys
import time as clock
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "gaia_dr4" / "transit_candidates"
CACHE = ROOT / "data" / "tess_troi"
PREFERENCE = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}
ALIASES = (1 / 3, 1 / 2, 1, 2, 3)
BIN_MIN = 10.0


def targets():
    allc = pd.read_csv(OUT / "troi_all.csv")
    unk = pd.read_csv(OUT / "troi_unknown_xmatch.csv")
    unk["group"] = "unknown"
    known = allc[allc.known_system.notna() & allc.transit_period.notna() & allc.phot_g_mean_mag.between(12, 14.5)]
    ctrl = known.sample(n=min(40, len(known)), random_state=1).copy()
    ctrl["group"] = "control"
    cols = ["source_id", "gaia_candidate_id", "known_system", "comments", "transit_reference_time", "transit_period",
            "transit_depth", "transit_duration", "num_in_transit", "ra", "dec", "phot_g_mean_mag", "group"]
    return pd.concat([ctrl[cols], unk[cols]], ignore_index=True)


def search(ra, dec):
    import lightkurve as lk
    for attempt in range(4):
        try:
            return lk.search_lightcurve(f"{ra} {dec}", radius=3, mission="TESS")
        except Exception as exc:
            clock.sleep(10 * (attempt + 1))
    raise RuntimeError("TESS search failed")


def load(ra, dec, cache):
    res = search(ra, dec)
    best = {}
    for i in range(len(res)):
        author = res[i].author[0]
        if author not in PREFERENCE:
            continue
        sector, exptime = res[i].mission[0], float(res[i].exptime[0].value)
        if exptime < 100:                                  # skip 20-s "fast" files (large, no gain at 10-min bins)
            continue
        rank = (PREFERENCE[author], exptime)
        if sector not in best or rank < best[sector][0]:
            best[sector] = (rank, i)
    out = []
    for _, i in sorted(best.values()):
        item = res[i]
        author = item.author[0]
        try:
            lc = item.download(download_dir=str(cache), quality_bitmask="default")
        except Exception:
            continue
        if author == "QLP":
            for column in ("kspsap_flux", "det_flux"):
                if column in lc.colnames:
                    lc = lc.select_flux(column)
                    break
        lc = lc.remove_nans()
        if len(lc) < 200:
            continue
        lc = lc.normalize()
        t, f = np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float)
        good = np.isfinite(t) & np.isfinite(f)
        out.append((item.mission[0].replace("TESS Sector ", ""), author, float(item.exptime[0].value), t[good], f[good]))
    return out


def prepare(sectors, dur_d):
    import lightkurve as lk
    ts, fs = [], []
    window = max(1.0, 3 * dur_d)
    for _, _, exptime, t, f in sectors:
        lc = lk.LightCurve(time=t, flux=f)
        n = int(window * 86400 / exptime) | 1
        try:
            flat = lc.flatten(window_length=max(n, 5), polyorder=2, break_tolerance=10, sigma=3, niters=5)
        except Exception:
            continue
        ft = np.asarray(flat.flux.value, float)
        s = 1.4826 * np.nanmedian(np.abs(ft - np.nanmedian(ft)))
        keep = np.isfinite(ft) & (ft < 1 + 4 * s)
        tt, ff = t[keep], ft[keep]
        width = BIN_MIN / 1440
        if exptime < BIN_MIN * 60 * 0.99:
            idx = np.floor((tt - tt[0]) / width).astype(int)
            n = np.bincount(idx)
            ok = n >= max(1, int(0.6 * BIN_MIN * 60 / exptime))
            tt = (np.bincount(idx, tt)[ok] / n[ok])
            ff = (np.bincount(idx, ff)[ok] / n[ok])
        ts.append(tt)
        fs.append(ff)
    if not ts:
        return None, None
    t, f = np.concatenate(ts), np.concatenate(fs)
    o = np.argsort(t)
    return t[o], f[o]


def box_test(t, f, period, dur_d):
    from astropy.timeseries import BoxLeastSquares
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    bls = BoxLeastSquares(t, f, dy=np.full_like(f, sig))
    best = None
    for k in ALIASES:
        P = period * k
        if P > 0.5 * (t.max() - t.min()) or P < 0.2:
            continue
        durs = np.unique(np.clip(np.array([0.5, 0.75, 1.0, 1.5]) * dur_d, 0.5 / 24, 0.3 * P))
        grid = np.linspace(P * 0.997, P * 1.003, 301)
        r = bls.power(grid, durs, objective="snr", oversample=10)
        i = int(np.nanargmax(r.depth_snr))
        cand = dict(alias=k, period=float(r.period[i]), depth=float(r.depth[i]), depth_err=float(r.depth_err[i]),
                    snr=float(r.depth_snr[i]), duration_h=float(r.duration[i] * 24), t0=float(r.transit_time[i]))
        if best is None or cand["snr"] > best["snr"]:
            best = cand
        if k == 1:
            at_gaia = cand
    return best, at_gaia if "at_gaia" in locals() else best, sig


def free_bls(t, f):
    from astropy.timeseries import BoxLeastSquares
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    # 30-min bins for speed
    width = 30 / 1440
    idx = np.floor((t - t[0]) / width).astype(int)
    n = np.bincount(idx)
    ok = n > 0
    tb, fb = np.bincount(idx, t)[ok] / n[ok], np.bincount(idx, f)[ok] / n[ok]
    span = tb.max() - tb.min()
    bls = BoxLeastSquares(tb, fb, dy=np.full_like(fb, sig / np.sqrt(3)))
    pmax = min(30.0, span / 2)
    res = bls.autopower([1 / 24, 2 / 24, 4 / 24, 6 / 24], minimum_period=0.3, maximum_period=pmax, objective="snr",
                        frequency_factor=2.0)
    i = int(np.nanargmax(res.depth_snr))
    return dict(period=float(res.period[i]), depth=float(res.depth[i]), snr=float(res.depth_snr[i]),
                duration_h=float(res.duration[i] * 24))


def work(row):
    sid = int(row["source_id"])
    out_json = OUT / "tess" / f"{sid}.json"
    if out_json.exists():
        return json.loads(out_json.read_text())
    cache = CACHE / str(sid)
    rec = dict(source_id=sid, group=row["group"], gaia_candidate_id=row["gaia_candidate_id"])
    try:
        P, dmag, dur = row["transit_period"], row["transit_depth"], row["transit_duration"]
        if not np.isfinite(P):
            rec["verdict"] = "no_gaia_params"
        else:
            dur = float(dur) if np.isfinite(dur) and dur > 0 else 0.1
            exp = 1 - 10 ** (-0.4 * dmag / 1000)
            rec.update(expected_depth=exp, gaia_period=P, gaia_duration_h=dur * 24)
            sectors = load(row["ra"], row["dec"], cache)
            rec["sectors"] = ",".join(s[0] for s in sectors)
            rec["authors"] = ",".join(sorted({s[1] for s in sectors}))
            t, f = prepare(sectors, dur)
            if t is None or len(t) < 500:
                rec["verdict"] = "no_data"
            else:
                best, at_gaia, sig = box_test(t, f, P, dur)
                rec.update(n_points=int(len(t)), span_d=float(t.max() - t.min()), rms_10min=float(sig),
                           best=best, at_gaia=at_gaia, free=free_bls(t, f))
                ratio = best["depth"] / exp
                if best["snr"] >= 7 and ratio >= 0.3:
                    v = "seen"
                elif exp / max(best["depth_err"], 1e-9) >= 7 and ratio < 0.3:
                    v = "not_seen"
                else:
                    v = "weak"
                rec.update(depth_ratio=float(ratio), expected_snr=float(exp / max(best["depth_err"], 1e-9)), verdict=v)
    except Exception as exc:
        rec["verdict"] = "error"
        rec["error"] = f"{exc.__class__.__name__}: {exc}"
        rec["trace"] = traceback.format_exc()[-800:]
    finally:
        shutil.rmtree(cache, ignore_errors=True)
    if rec["verdict"] != "error":
        out_json.write_text(json.dumps(rec, default=float))
    return rec


def run(workers, limit):
    (OUT / "tess").mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    tg = targets()
    if limit:
        tg = pd.concat([tg[tg.group == "control"].head(limit), tg[tg.group == "unknown"].head(limit)])
    rows = tg.to_dict("records")
    done = 0
    with ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(work, r): r["source_id"] for r in rows}
        for fu in as_completed(futs):
            done += 1
            r = fu.result()
            print(f"{done}/{len(rows)} {r['source_id']} {r['group']} {r['verdict']} "
                  f"{r.get('depth_ratio', float('nan')):.2f} {r.get('error', '')}", flush=True)
    summary()


def summary():
    tg = targets().set_index("source_id")
    recs = [json.loads(p.read_text()) for p in sorted((OUT / "tess").glob("*.json"))]
    rows = []
    for r in recs:
        b, g, fr = r.get("best") or {}, r.get("at_gaia") or {}, r.get("free") or {}
        rows.append(dict(source_id=r["source_id"], group=r["group"], gaia_candidate_id=r["gaia_candidate_id"],
                         verdict=r["verdict"], expected_depth=r.get("expected_depth"), depth_ratio=r.get("depth_ratio"),
                         expected_snr=r.get("expected_snr"), best_alias=b.get("alias"), best_period=b.get("period"),
                         best_depth=b.get("depth"), best_snr=b.get("snr"), best_dur_h=b.get("duration_h"),
                         best_t0_btjd=b.get("t0"), gaia_period=r.get("gaia_period"),
                         gaia_duration_h=r.get("gaia_duration_h"), free_period=fr.get("period"),
                         free_depth=fr.get("depth"), free_snr=fr.get("snr"), sectors=r.get("sectors"),
                         authors=r.get("authors"), rms_10min=r.get("rms_10min")))
    df = pd.DataFrame(rows)
    if df.empty:
        print("nothing yet")
        return
    df = df.join(tg[["known_system", "comments", "phot_g_mean_mag", "ra", "dec"]], on="source_id")
    df.to_csv(OUT / "tess_check.csv", index=False)
    print(pd.crosstab(df.group, df.verdict, margins=True))
    unk = df[df.group == "unknown"]
    print("\nunknown, by Gaia comment:")
    print(pd.crosstab(unk.comments.fillna("-"), unk.verdict))
    seen = unk[unk.verdict == "seen"].sort_values("best_snr", ascending=False)
    pd.set_option("display.width", 250)
    print("\nseen (unknown):")
    print(seen[["source_id", "gaia_candidate_id", "phot_g_mean_mag", "gaia_period", "best_alias", "best_period",
                "expected_depth", "best_depth", "best_snr", "best_dur_h", "free_period", "free_snr", "comments"]].to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["run", "summary"])
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    if a.mode == "run":
        run(a.workers, a.limit)
    else:
        summary()


if __name__ == "__main__":
    main()
