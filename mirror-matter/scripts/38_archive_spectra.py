"""Search observatory archives for any spectra of the 13 spectroscopy targets (data/spectroscopy_targets.csv):
ESO (ObsCore TAP), MAST (CAOM ObsCore TAP: HST, etc.), Keck KOA (TAP), Gemini (jsonsummary API).
Positions are propagated with Gaia proper motions to each observation's epoch where the archive gives one;
the search radius is generous (30") and every hit is checked against the moving position."""
import io
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table

T = pd.read_csv("data/spectroscopy_targets.csv")
EPOCH = 2016.0  # Gaia DR3/DR4 positions here are from the DR4 table (ref. epoch 2017.5 for DR4)
EPOCH = 2017.5


def pos_at(r, year):
    dt = year - EPOCH
    dec = r.dec + r.pmdec * dt / 3.6e6
    ra = r.ra + r.pmra * dt / 3.6e6 / np.cos(np.radians(r.dec))
    return ra, dec


def sep(ra1, de1, ra2, de2):
    ra1, de1, ra2, de2 = map(np.radians, (ra1, de1, ra2, de2))
    return np.degrees(np.arccos(np.clip(np.sin(de1) * np.sin(de2) + np.cos(de1) * np.cos(de2) * np.cos(ra1 - ra2), -1, 1))) * 3600


def tap(url, q, timeout=120):
    r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=q), timeout=timeout)
    r.raise_for_status()
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()


def mjd_to_year(m):
    return 2000.0 + (np.asarray(m, float) - 51544.5) / 365.25


def search_obscore(name, url, extra=""):
    hits = []
    for _, r in T.iterrows():
        q = f"""SELECT obs_collection, instrument_name, dataproduct_type, t_min, s_ra, s_dec, obs_id, target_name, em_min, em_max
FROM ivoa.ObsCore WHERE dataproduct_type = 'spectrum' {extra}
AND 1 = CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {60 / 3600}))"""
        try:
            d = tap(url, q)
        except Exception as e:
            print(f"  {name} {r.dr3}: query failed {str(e)[:120]}")
            continue
        for _, h in d.iterrows():
            yr = mjd_to_year(h.t_min) if np.isfinite(h.t_min) else EPOCH
            ra, de = pos_at(r, yr)
            s = sep(ra, de, h.s_ra, h.s_dec)
            hits.append(dict(archive=name, dr3=r.dr3, sep_arcsec=s, year=yr, coll=h.obs_collection,
                             instr=h.instrument_name, obs_id=h.obs_id, target=h.target_name))
        time.sleep(0.3)
    return pd.DataFrame(hits)


def search_gemini():
    hits = []
    for _, r in T.iterrows():
        url = f"https://archive.gemini.edu/jsonsummary/notengineering/spectroscopy/ra={r.ra:.5f}/dec={r.dec:.5f}/sr=60"
        try:
            d = requests.get(url, timeout=60).json()
        except Exception as e:
            print(f"  Gemini {r.dr3}: failed {str(e)[:120]}")
            continue
        for h in d:
            try:
                yr = float(h.get("ut_datetime", "2017")[:4])
                ra, de = pos_at(r, yr)
                s = sep(ra, de, float(h["ra"]), float(h["dec"]))
            except Exception:
                s, yr = np.nan, np.nan
            hits.append(dict(archive="Gemini", dr3=r.dr3, sep_arcsec=s, year=yr, coll=h.get("program_id"),
                             instr=h.get("instrument"), obs_id=h.get("data_label"), target=h.get("object")))
    return pd.DataFrame(hits)


def search_koa():
    url = "https://koa.ipac.caltech.edu/TAP/sync"
    hits = []
    for inst in ["koa_lris", "koa_esi", "koa_deimos", "koa_mosfire", "koa_hires", "koa_kcwi", "koa_nires"]:
        for _, r in T.iterrows():
            mcol = "mjd" if inst in ("koa_hires", "koa_kcwi") else "mjd_obs"
            q = f"""SELECT koaid, ra, dec, {mcol} AS mjd_obs, targname, koaimtyp FROM {inst}
WHERE contains(point('icrs', ra, dec), circle('icrs', {r.ra}, {r.dec}, {60 / 3600})) = 1"""
            try:
                d = tap(url, q)
            except Exception as e:
                print(f"  KOA {inst} {r.dr3}: failed {str(e)[:100]}")
                continue
            for _, h in d.iterrows():
                if str(h.get("koaimtyp", "object")).lower() not in ("object", "nan", ""):
                    continue
                yr = mjd_to_year(h.mjd_obs) if np.isfinite(h.mjd_obs) else EPOCH
                ra, de = pos_at(r, yr)
                hits.append(dict(archive="KOA", dr3=r.dr3, sep_arcsec=sep(ra, de, h.ra, h.dec), year=yr,
                                 coll=inst, instr=inst, obs_id=h.koaid, target=h.targname))
    return pd.DataFrame(hits)


if __name__ == "__main__":
    out = []
    out.append(search_obscore("ESO", "https://archive.eso.org/tap_obs/sync"))
    print("ESO done", flush=True)
    out.append(search_obscore("MAST", "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"))
    print("MAST done", flush=True)
    out.append(search_gemini())
    print("Gemini done", flush=True)
    out.append(search_koa())
    print("KOA done", flush=True)
    H = pd.concat([o for o in out if len(o)], ignore_index=True) if any(len(o) for o in out) else pd.DataFrame()
    H.to_csv("data/archive_spectra_hits.csv", index=False)
    print("all hits within 60\" of the catalogue position:", len(H))
    if len(H):
        pd.set_option("display.width", 250)
        print(H.sort_values("sep_arcsec").head(40).to_string())
        print("within 5\" of the proper-motion position:", int((H.sep_arcsec < 5).sum()))
