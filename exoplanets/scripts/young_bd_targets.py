"""Young brown dwarfs (spectral type M6 or later) in Upper Sco, Ophiuchus and Taurus that K2 observed.

    .venv/bin/python scripts/young_bd_targets.py

Members with spectral types:
- Upper Sco: Luhman & Esplin 2020, J/AJ/160/44 table4 ("young stars toward Upper Sco");
- Ophiuchus: Esplin & Luhman 2020, J/AJ/159/282 table1;
- Taurus: Luhman 2018, J/AJ/156/271 table1.
They are downloaded from the VizieR IDIA mirror into data/young_bd/ (the CDS server is often
unreachable). K2 target lists of campaigns 2 (Upper Sco + Oph), 4 and 13 (Taurus) and 15 (Upper
Sco) come from the KeplerGO website repository. At 1-10 Myr the substellar boundary lies near M6
(Luhman), so M6 and later counts as a brown dwarf here; L types are planetary-mass objects.
Writes samples/young_bd_k2.csv: one row per object and campaign.
"""
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "data" / "young_bd"
CATS = {  # region: (file, table)
    "USco": ("J_AJ_160_44.tsv", "J_AJ_160_44_table4"),
    "Oph": ("J_AJ_159_282.tsv", "J_AJ_159_282_table1"),
    "Tau": ("J_AJ_156_271.tsv", "J_AJ_156_271_table1"),
}
CAMPAIGNS = {"USco": [2, 15], "Oph": [2], "Tau": [4, 13]}
MATCH_ARCSEC = 4.0


def read_vizier_table(path, table):
    """One table of a multi-table VizieR asu-tsv dump."""
    lines = path.read_text().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("#Table") and table + ":" in l)
    i = start + 1
    while lines[i].startswith("#") or not lines[i].strip():
        i += 1
    body = []
    for l in lines[i:]:
        if not l.strip() or l.startswith("#"):
            break
        body.append(l)
    d = pd.read_csv(io.StringIO("\n".join([body[0]] + body[3:])), sep="\t", dtype=str)
    return d.apply(lambda c: c.str.strip())


def spt_number(s):
    """M0 -> 0, M6.5 -> 6.5, L0 -> 10, T0 -> 20; first type of a range or list; NaN if not M/L/T."""
    m = re.match(r"\s*([MLT])\s*(\d+(?:\.\d+)?)", s or "")
    if not m:
        return np.nan
    return {"M": 0, "L": 10, "T": 20}[m.group(1)] + float(m.group(2))


def load_members():
    rows = []
    for region, (f, table) in CATS.items():
        d = read_vizier_table(D / f, table)
        d["region"] = region
        d["spt_num"] = d.SpType.fillna("").map(spt_number)
        rows.append(d)
    m = pd.concat(rows, ignore_index=True)
    for c in ["RAJ2000", "DEJ2000", "plx", "Gmag", "GRPmag", "Jmag", "Ksmag"]:
        if c in m:
            m[c] = pd.to_numeric(m[c], errors="coerce")
    return m


def load_k2(c):
    t = pd.read_csv(D / f"K2Campaign{c}targets.csv", skipinitialspace=True, dtype=str)
    t.columns = ["epic", "ra", "dec", "kp", "programs"]
    for k in ["ra", "dec", "kp"]:
        t[k] = pd.to_numeric(t[k], errors="coerce")
    t = t.dropna(subset=["ra", "dec"])
    t["campaign"] = c
    return t


def main():
    m = load_members()
    bd = m[m.spt_num >= 6].copy()
    print(f"members with a spectral type >= M6: {len(bd)} "
          f"({bd.region.value_counts().to_dict()})")
    out = []
    for region, cs in CAMPAIGNS.items():
        r = bd[bd.region == region]
        for c in cs:
            t = load_k2(c)
            ra0, de0 = np.radians(t.ra.values), np.radians(t.dec.values)
            for _, s in r.iterrows():
                ra, de = np.radians(s.RAJ2000), np.radians(s.DEJ2000)
                cosd = np.sin(de) * np.sin(de0) + np.cos(de) * np.cos(de0) * np.cos(ra0 - ra)
                sep = np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 3600
                j = np.argmin(sep)
                if sep[j] < MATCH_ARCSEC:
                    k = t.iloc[j]
                    out.append({"twomass": s["2MASS"], "region": region, "spt": s.SpType,
                                "spt_num": s.spt_num, "ra": s.RAJ2000, "dec": s.DEJ2000,
                                "plx": s.plx, "Gmag": s.Gmag, "Jmag": s.get("Jmag", np.nan),
                                "epic": k.epic, "campaign": c, "kp": k.kp, "sep_arcsec": sep[j],
                                "programs": k.programs})
    out = pd.DataFrame(out).sort_values(["region", "spt_num"])
    out.to_csv(ROOT / "samples" / "young_bd_k2.csv", index=False)
    print(f"observed by K2: {out.twomass.nunique()} objects, {len(out)} object-campaigns")
    print(out.groupby(["region", "campaign"]).size().to_string())
    print("spectral types:", out.drop_duplicates("twomass").spt_num.round().value_counts()
          .sort_index().to_dict())
    print("Kp:", out.kp.describe()[["min", "25%", "50%", "75%", "max"]].round(1).to_dict())


if __name__ == "__main__":
    main()
