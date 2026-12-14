"""Bondi-nugget hypothesis, part 20: the saturated-nugget region (4139 sources, script 45) against all Roman data in MAST.

13.12.2026 MAST did not answer cone searches; on 14.12.2026 its CAOM TAP service answered. Steps:
  1. all ROMAN observations (dbo.obspointing) summarised on a 0.1-deg grid (cell centre, number of records);
  2. sources within 0.3 deg of a non-empty cell are tested exactly: Roman records in a box on the indexed s_ra/s_dec
     columns (ADQL CONTAINS timed out on 14.12.2026), then point-in-polygon on their s_region locally;
  3. for every covered source: number of records, filters, dates (MJD), and its class from script 45.
Outputs: data/roman_mast_cells.csv, data/roman_mast_coverage.csv, data/roman_mast.log
"""
import re
import time

import numpy as np
import pandas as pd
import pyvo
import astropy.units as u
from astropy.coordinates import SkyCoord

TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/caom"


def search(s, q, tries=3, **kw):
    for k in range(tries):
        try:
            return s.search(q, **kw).to_table().to_pandas()
        except Exception as e:  # MAST TAP sometimes answers 504
            print(f"    retry {k + 1}: {repr(e)[:120]}", flush=True)
            time.sleep(10)
    return None


def inside(region, ra, dec):
    """Point in an STC-S POLYGON (or CIRCLE) string; small fields, tangent-plane approximation."""
    region = str(region).upper()
    if region.startswith("CIRCLE"):
        v = [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:E[-+]?\d+)?", region)]
        return SkyCoord(v[0] * u.deg, v[1] * u.deg).separation(SkyCoord(ra * u.deg, dec * u.deg)).deg < v[2]
    hit = False
    for part in region.split("POLYGON")[1:]:
        v = np.array([float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:E[-+]?\d+)?", part)])
        if len(v) < 6:
            continue
        x = ((v[0::2] - ra + 180) % 360 - 180) * np.cos(np.radians(dec))
        y = v[1::2] - dec
        n = len(x)
        c = False
        for i in range(n):
            j = (i - 1) % n
            if (y[i] > 0) != (y[j] > 0) and 0 < (x[j] - x[i]) * (0 - y[i]) / (y[j] - y[i]) + x[i]:
                c = not c
        hit = hit or c
    return hit


def main():
    s = pyvo.dal.TAPService(TAP)
    t0 = time.time()
    cells = search(s, "SELECT ROUND(s_ra,1) AS ra, ROUND(s_dec,1) AS dec, COUNT(*) AS n FROM dbo.obspointing "
                      "WHERE obs_collection='ROMAN' GROUP BY ROUND(s_ra,1), ROUND(s_dec,1)", maxrec=500000)
    nan = cells[cells.ra.isna()].n.sum()
    cells = cells.dropna()
    cells.to_csv("data/roman_mast_cells.csv", index=False)
    span = search(s, "SELECT MIN(t_min) AS t0, MAX(t_max) AS t1, COUNT(*) AS n FROM dbo.obspointing WHERE obs_collection='ROMAN'")
    print(f"ROMAN records in MAST: {span.n[0]} ({nan} without position), MJD {span.t0[0]:.1f}-{span.t1[0]:.1f}; "
          f"{len(cells)} occupied 0.1-deg cells, ~{(0.01 * np.cos(np.radians(cells.dec))).sum():.0f} deg^2 [{time.time() - t0:.0f} s]")
    D = pd.read_csv("data/saturated_region.csv")
    S = SkyCoord(D.ra.values * u.deg, D.dec.values * u.deg)
    C = SkyCoord(cells.ra.values * u.deg, cells.dec.values * u.deg)
    _, d, _ = S.match_to_catalog_sky(C)
    near = np.where(d.deg < 0.3)[0]
    print(f"sources of the saturated-nugget region within 0.3 deg of a Roman cell: {len(near)} of {len(D)}")
    rows = []
    for i in near:
        r = D.iloc[i]
        dra = 0.3 / max(np.cos(np.radians(r.dec)), 0.05)
        q = (f"SELECT filters, t_min, obs_id, s_region FROM dbo.obspointing WHERE obs_collection='ROMAN' AND "
             f"s_dec BETWEEN {r.dec - 0.3:.5f} AND {r.dec + 0.3:.5f} AND s_ra BETWEEN {r.ra - dra:.5f} AND {r.ra + dra:.5f}")
        o = search(s, q, maxrec=200000)
        if o is not None:
            o = o[[inside(g, r.ra, r.dec) for g in o.s_region]]
        n = -1 if o is None else len(o)
        rows.append(dict(source_id=r.source_id, ra=r.ra, dec=r.dec, G=r.phot_g_mean_mag, MG=r.MG, bp_rp=r.bp_rp,
                         cls=r.cls, zone=r.zone, main_id=r.main_id, sp_type=r.sp_type, n_roman=n,
                         filters=",".join(sorted(set(o.filters.astype(str)))) if n > 0 else "",
                         mjd_first=o.t_min.min() if n > 0 else np.nan, mjd_last=o.t_min.max() if n > 0 else np.nan))
        print(f"  {r.source_id} ({r.cls}; {r.zone}): {n} Roman records" + (f", {rows[-1]['filters']}" if n > 0 else ""),
              flush=True)
    R = pd.DataFrame(rows)
    R.to_csv("data/roman_mast_coverage.csv", index=False)
    cov = R[R.n_roman > 0]
    print(f"\ncovered by Roman: {len(cov)} sources; failed queries: {(R.n_roman < 0).sum()}")
    if len(cov):
        print(cov.groupby(["zone", "cls"]).size().to_string())
        print(cov[["source_id", "G", "MG", "bp_rp", "cls", "main_id", "sp_type", "n_roman", "filters"]].to_string(index=False))


if __name__ == "__main__":
    main()
