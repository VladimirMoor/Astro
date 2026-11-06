"""Quiet dwarfs without a KOI for the stage-3 search, ranked by 6-h CDPP.

    .venv/bin/python scripts/select_nokoi.py --start 0 --n 3000 --out samples/nokoi_quiet.csv
    .venv/bin/python scripts/select_nokoi.py --start 3000 --n 5000 --out samples/nokoi_quiet2.csv

DR25 stellar table (NASA Exoplanet Archive, q1_q17_dr25_stellar; cached in data/dr25_stellar.csv).
Kept: no KOI (nkoi = 0), not in the Villanova EB catalogue, log g >= 4, Teff 4000-6500 K, at least 14
quarters of data. Sorted by rrmscdpp06p0 (quietest first); rows start ... start + n are written.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data" / "dr25_stellar.csv"
TAP = ("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+kepid,teff,logg,radius,mass,kepmag,"
       "nconfp,nkoi,ntce,st_quarters,dutycycle,dataspan,rrmscdpp03p0,rrmscdpp06p0,rrmscdpp12p0+from+"
       "q1_q17_dr25_stellar&format=csv")


def dr25():
    if not CACHE.exists():
        import requests
        r = requests.get(TAP, timeout=600)
        r.raise_for_status()
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_bytes(r.content)
    return pd.read_csv(CACHE)


def ranked():
    d = dr25()
    eb = pd.read_csv(ROOT / "samples" / "villanova_eb_catalog.csv", comment="#", header=None, usecols=[0])[0]
    quarters = d.st_quarters.astype(str).str.count("1")
    s = d[(d.nkoi == 0) & ~d.kepid.isin(eb) & (d.logg >= 4) & d.teff.between(4000, 6500) & (quarters >= 14)]
    s = s.assign(n_quarters=quarters).sort_values("rrmscdpp06p0", kind="stable").reset_index(drop=True)
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    s = ranked().iloc[args.start:args.start + args.n]
    out = pd.DataFrame({"name": "KIC" + s.kepid.astype(str), "kic": s.kepid, "eb": 0, "teff": s.teff, "logg": s.logg,
                        "radius": s.radius, "kepmag": s.kepmag, "cdpp6h_ppm": s.rrmscdpp06p0,
                        "n_quarters": s.n_quarters, "ntce": s.ntce})
    out.to_csv(ROOT / args.out, index=False)
    print(f"{len(out)} stars, CDPP 6 h {out.cdpp6h_ppm.min():.1f}-{out.cdpp6h_ppm.max():.1f} ppm, "
          f"median Kp {out.kepmag.median():.2f}, {int((out.ntce > 0).sum())} with a TCE -> {args.out}")


if __name__ == "__main__":
    sys.exit(main())
