"""SDSS-V DR19 (Milky Way Mapper, BOSS) cross-match of the DR4 sub-WD sample.

Uses the DR19 CasJobs/SkyServer SQL endpoint and Gaia DR3 source_id
(dr3_source_id column of data/dr4_subwd.fits).

Outputs
  data/sdss_dr19_boss_allstar.fits   matched mwm_boss_allstar rows
  data/sdss_dr19_targets.fits        mwm_targets rows (targeted, maybe not observed)
  data/sdss_dr19_wd_pipes.fits       SnowWhite WD pipeline results, if any
"""
import io
import sys

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

DR = sys.argv[1] if len(sys.argv) > 1 else "dr19"  # also works for dr20 (same table names)
U = f"https://skyserver.sdss.org/{DR}/SkyServerWS/SearchTools/SqlSearch"


def q(sql, tries=8):
    import time
    for k in range(tries):
        try:
            r = requests.get(U, params=dict(cmd=sql, format="csv"), timeout=(20, 300))
            r.raise_for_status()
            break
        except requests.RequestException as e:
            print(f"  retry {k+1}: {type(e).__name__}", flush=True)
            time.sleep(15 * (k + 1))
    else:
        raise RuntimeError(f"SkyServer {DR} unreachable")
    body = r.text.split("\n", 1)[1]  # drop '#Table1'
    if body.startswith("#") or body.count("\n") < 1:
        return None
    df = pd.read_csv(io.StringIO(body))
    return None if len(df) == 0 else Table.from_pandas(df)


def qchunks(ids, make, n=32):
    from astropy.table import vstack
    out = []
    for i in range(0, len(ids), n):
        t = q(make(",".join(map(str, ids[i:i + n]))))
        if t is not None:
            out.append(t)
    if not out:
        return None
    try:
        return vstack(out)
    except Exception:  # mixed dtypes between chunks (e.g. all-empty columns read as float)
        for t in out:
            for c in t.colnames:
                if any(c in u.colnames and u[c].dtype.kind != t[c].dtype.kind for u in out):
                    t[c] = t[c].astype(str)
        return vstack(out)


def cols(table):
    t = q("SELECT c.name FROM sys.columns c JOIN sys.tables t ON c.object_id=t.object_id "
          f"WHERE t.name='{table}'")
    return list(t["name"])


def main():
    t = Table.read("data/dr4_subwd.fits")
    ids = [int(x) for x in t["dr3_source_id"] if x and int(x) > 0]
    idl = ",".join(map(str, ids))
    print(f"{len(ids)} DR3 ids")

    a = qchunks(ids, lambda il: "SELECT sdss_id,gaia_dr3_source_id,ra,dec,g_mag,bp_mag,rp_mag,plx,"
          "n_boss_visits,boss_min_mjd,boss_max_mjd,snr,run2d,telescope,"
          "xcsao_teff,v_rad,spectrum_pk,catalogid "
          f"FROM mwm_boss_allstar WHERE gaia_dr3_source_id IN ({il})")
    print("mwm_boss_allstar:", 0 if a is None else len(a))
    if a is not None:
        print(a)
        a.write(f"data/sdss_{DR}_boss_allstar.fits", overwrite=True)

    tc = cols("mwm_targets")
    gcol = [c for c in tc if "gaia" in c.lower() and "dr3" in c.lower()]
    print("mwm_targets gaia cols:", gcol)
    if gcol:
        b = qchunks(ids, lambda il: f"SELECT * FROM mwm_targets WHERE {gcol[0]} IN ({il})")
        print("mwm_targets:", 0 if b is None else len(b))
        if b is not None:
            keep = [c for c in b.colnames if c in
                    (gcol[0], "sdss_id", "carton", "program", "mapper", "category",
                     "catalogid", "ra", "dec")]
            print(b[keep] if keep else b)
            b.write(f"data/sdss_{DR}_targets.fits", overwrite=True)

    if a is not None:
        sid = ",".join(map(str, a["sdss_id"]))
        sw = q(f"SELECT * FROM snow_white_boss_star WHERE sdss_id IN ({sid})")
        print("snow_white_boss_star:", 0 if sw is None else len(sw))
        if sw is not None:
            print(sw)
            sw.write(f"data/sdss_{DR}_wd_pipes.fits", overwrite=True)


if __name__ == "__main__":
    sys.exit(main())
