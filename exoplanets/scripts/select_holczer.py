"""Sample 3: KOIs whose transits Holczer et al. 2016 flagged, lost or timed at the edge of their window.

    .venv/bin/python scripts/select_holczer.py [--cache data/holczer] [--offline] [--mirror idia]

Holczer timed each transit in a window of about +-0.5 transit durations around a
linear ephemeris, so a transit shifted further shows up as an O-C stuck near half a
duration, as a flagged (Out != 0) transit, or as a missing epoch. Takes table2
(per KOI) and table3 (per transit) of J/ApJS/225/9 from the VizieR Tokyo mirror,
one query per KOI (large dumps get truncated; KOIs whose query fails are reported
and can be fetched by rerunning), keeps P = 5-60 d with single-transit S/N >= 7 and
selects:
  - every KOI with |O-C| above one transit duration somewhere (known large TTVs, as controls);
  - S/N >= 15 KOIs with a run of >= 3 consecutive flagged or missing epochs, > 15 %
    flagged transits, or < 75 % of the expected number of transits.
Writes samples/holczer_flagged.csv (cumulative-table columns, for run_sample.py).
"""

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
MIRRORS = {"tokyo": "http://vizier.nao.ac.jp/viz-bin/asu-tsv", "idia": "http://vizier.idia.ac.za/viz-bin/asu-tsv",
           "cds": "http://vizier.cds.unistra.fr/viz-bin/asu-tsv"}
MIRROR = MIRRORS["tokyo"]
EXOARCHIVE = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
KEPLER_SPAN = 1410.0                                   # days, Q1-Q17


def _curl(url, timeout=120):
    return subprocess.run(["curl", "-s", "-m", str(timeout), url], capture_output=True, text=True).stdout


def _rows(tsv):
    return [line.split("\t") for line in tsv.splitlines() if line and not line.startswith("#")][3:]


def per_koi(cache):
    path = cache / "holczer_t2.csv"
    if path.exists():
        return pd.read_csv(path)
    cols = ["KIC", "KOI", "Nt", "Per", "Dur", "Depth", "SNR"]
    rows = _rows(_curl(f"{MIRROR}?-source=J/ApJS/225/9/table2&-out.max=5000&-out={','.join(cols)}", 300))
    t2 = pd.DataFrame([r[:len(cols)] for r in rows if len(r) >= len(cols)], columns=cols).apply(pd.to_numeric, errors="coerce")
    t2 = t2.dropna(subset=["KIC", "KOI"])
    t2.to_csv(path, index=False)
    return t2


def per_transit(koi):
    url = f"{MIRROR}?-source=J/ApJS/225/9/table3&KOI={koi:.2f}&-out.max=3000&-out=KOI,N,tn,O-C,e_O-C,Out"
    for _ in range(3):
        out = _curl(url)
        if "#RESOURCE" in out or "#Table" in out:
            return pd.DataFrame([[float(r[0]), int(r[1]), float(r[2]), float(r[3] or "nan"), float(r[4] or "nan"),
                                  int(r[5] or 0)] for r in _rows(out) if len(r) >= 6],
                                columns=["KOI", "N", "tn", "oc", "e_oc", "Out"])
    return None


def longest_bad_run(g):
    """Longest run of consecutive epochs that are flagged or absent."""
    n = np.arange(g.N.min(), g.N.max() + 1)
    best = cur = 0
    for bad in ~np.isin(n, g.N[g.Out == 0]):
        cur = cur + 1 if bad else 0
        best = max(best, cur)
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", default=str(ROOT / "data" / "holczer"))
    parser.add_argument("--offline", action="store_true", help="use only the cached per-transit tables")
    parser.add_argument("--mirror", choices=sorted(MIRRORS), default="tokyo", help="VizieR mirror (some are often down)")
    args = parser.parse_args()
    global MIRROR
    MIRROR = MIRRORS[args.mirror]
    cache = Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)

    t2 = per_koi(cache)
    t2["KOI"] = t2.KOI.round(2)
    sel = t2[(t2.Per >= 5) & (t2.Per <= 60) & (t2.SNR >= 7)]
    t3_path = cache / "holczer_t3_sel.csv"
    t3 = pd.read_csv(t3_path) if t3_path.exists() else pd.DataFrame(columns=["KOI", "N", "tn", "oc", "e_oc", "Out"])
    t3["KOI"] = t3.KOI.astype(float).round(2)
    todo = sel.KOI[~sel.KOI.isin(t3.KOI)]
    if len(todo) and not args.offline:
        with ThreadPoolExecutor(4) as ex:
            got = list(ex.map(per_transit, todo))
        failed = sum(g is None for g in got)
        t3 = pd.concat([t3] + [g for g in got if g is not None and len(g)], ignore_index=True)
        t3["KOI"] = t3.KOI.round(2)
        t3.to_csv(t3_path, index=False)
        print(f"fetched {len(todo) - failed} of {len(todo)} KOIs" + (f"; {failed} failed, rerun to retry" if failed else ""))
    print(f"{len(sel)} KOIs with P 5-60 d and S/N >= 7, {t3.KOI.nunique()} with per-transit data")

    rows = []
    for koi, g in t3[t3.KOI.isin(sel.KOI)].groupby("KOI"):
        p = sel[sel.KOI == koi].iloc[0]
        rows.append(dict(KOI=koi, snr=p.SNR, n=len(g), frac_meas=len(g) / (KEPLER_SPAN / p.Per),
                         bad_run=longest_bad_run(g), frac_flag=float((g.Out != 0).mean()),
                         max_oc_over_dur=np.nanmax(np.abs(g.oc)) / (p.Dur * 60)))
    m = pd.DataFrame(rows)
    strong = m.snr >= 15
    pick = m[(m.max_oc_over_dur >= 1.0)
             | (strong & ((m.bad_run >= 3) | (m.frac_flag > 0.15) | (m.frac_meas < 0.75)))]

    cumulative = pd.read_csv(StringIO(_curl(
        f"{EXOARCHIVE}?query=select+kepoi_name,kepid,kepler_name,koi_disposition,koi_period,koi_time0bk,"
        "koi_duration,koi_depth,koi_model_snr+from+cumulative&format=csv", 600)))
    cumulative["KOI"] = cumulative.kepoi_name.str[1:].astype(float).round(2)
    out = cumulative.merge(pick, on="KOI")
    out.drop(columns="KOI").to_csv(ROOT / "samples" / "holczer_flagged.csv", index=False)
    print(f"{len(out)} KOIs selected: {out.koi_disposition.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
