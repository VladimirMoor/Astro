"""Literature status of the DR4 sub-WD sample (SIMBAD).

For every object: SIMBAD main id, object type, spectral type, the bibcode the
spectral type comes from and the number of references. Spectral types from
Gaia XP low-resolution classifications (Vincent+2024, Jimenez-Esteban+2023)
are flagged separately from slit/fibre spectroscopy.

The CDS primary SIMBAD (simbad.cds.unistra.fr) and VizieR returned 404 /
'Page unavailable' on 2026-12-11; the Harvard SIMBAD mirror is used.

Output: data/simbad_subwd.csv (raw), data/subwd_literature.fits,
        data/subwd_no_classification.csv, printed summary.
"""
import io
import time

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

SIMBAD = "https://simbad.harvard.edu/simbad/sim-tap/sync"
XP_BIBCODES = {"2024A&A...682A...5V": "Vincent+2024 (XP)",
               "2023MNRAS.518.5106J": "Jimenez-Esteban+2023 (XP)"}


def tap(url, adql, tries=5):
    for k in range(tries):
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL",
                                              FORMAT="csv", QUERY=adql),
                              timeout=(20, 300))
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except requests.RequestException as e:
            print(f"  retry {k+1}: {e}", flush=True)
            time.sleep(10 * (k + 1))
    raise RuntimeError(url)


def our_spectra():
    """source_id -> survey(s) of the archival spectra measured in scripts 19-30."""
    sp = {}
    for f, tag in [("data/desi_dr1_lines.fits", "DESI"), ("data/sdss_dr17_lines.fits", "SDSS17"),
                   ("data/sdss_dr19_lines.fits", "SDSS-V19")]:
        try:
            for s in Table.read(f)["source_id"]:
                sp.setdefault(int(s), set()).add(tag)
        except FileNotFoundError:
            pass
    return {k: "+".join(sorted(v)) for k, v in sp.items()}


def main():
    t = Table.read("data/dr4_subwd.fits")
    good = [int(x) for x in t["dr3_source_id"] if x and int(x) > 0]
    idl = ",".join(f"'Gaia DR3 {i}'" for i in good)
    s = tap(SIMBAD, "SELECT i.id AS gid, b.oid, b.main_id, b.otype, b.sp_type, b.sp_qual, "
                    "b.sp_bibcode, b.nbref "
                    f"FROM ident i JOIN basic b ON i.oidref=b.oid WHERE i.id IN ({idl})")
    s["dr3_source_id"] = s["gid"].str.replace("Gaia DR3 ", "").astype(np.int64)
    s = s.drop(columns=["gid"])
    s.to_csv("data/simbad_subwd.csv", index=False)
    print(f"SIMBAD matched {len(s)} / {len(good)}")

    df = t["source_id", "dr3_source_id", "MG", "bp_rp", "dM_below_wd"].to_pandas()
    df = df.merge(s, on="dr3_source_id", how="left")
    spec = our_spectra()
    df["our_spec"] = df["source_id"].map(spec).fillna("")
    df["sp_src"] = np.where(df["sp_type"].isna(), "none",
                            np.where(df["sp_bibcode"].isin(list(XP_BIBCODES)), "XP", "spectroscopy"))
    df["sp_class"] = df["sp_type"].fillna("").str.extract(r"^(D[A-Z]*)")[0].fillna("")
    for c in ("main_id", "otype", "sp_type", "sp_qual", "sp_bibcode"):
        df[c] = df[c].fillna("").astype(str)
    df["nbref"] = df["nbref"].fillna(0).astype(int)
    Table.from_pandas(df.drop(columns=["oid"])).write("data/subwd_literature.fits", overwrite=True)

    has = df["our_spec"] != ""
    print(f"\n{len(df)} objects; {has.sum()} with our archival spectra")
    print("\nSIMBAD otype:", dict(df["otype"].value_counts()))
    print("\nSpectral-type source vs our spectra:")
    print(pd.crosstab(df["sp_src"], has.map({True: "our spectrum", False: "no spectrum"})))
    print("\nLiterature spectroscopic classes, objects WITHOUT our spectra:")
    print(dict(df[(~has) & (df["sp_src"] == "spectroscopy")]["sp_type"].value_counts()))
    print("\nXP classes, objects WITHOUT our spectra:")
    print(dict(df[(~has) & (df["sp_src"] == "XP")]["sp_type"].value_counts()))
    print("\nAgreement for objects WITH our spectra (literature vs our verdict is in REPORT):")
    print(df[has][["source_id", "sp_type", "sp_bibcode", "our_spec"]].to_string(index=False))
    print("\nNon-DA/DC literature classes (all objects):")
    odd = df[df["sp_class"].str.match(r"^(DZ|DQ|DAH|D$|DZA)") | df["sp_type"].str.contains("ir")]
    print(odd[["source_id", "MG", "bp_rp", "main_id", "sp_type", "sp_bibcode", "our_spec"]]
          .to_string(index=False))
    none = df[(~has) & (df["sp_src"] == "none")]
    print(f"\nNo spectral type anywhere and no spectrum of ours: {len(none)}; "
          f"otype {dict(none['otype'].value_counts())}")
    none[["source_id", "dr3_source_id", "MG", "bp_rp", "dM_below_wd", "main_id", "otype", "nbref"]] \
        .to_csv("data/subwd_no_classification.csv", index=False)


if __name__ == "__main__":
    main()
