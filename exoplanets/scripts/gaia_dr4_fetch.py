"""Fetch everything Gaia DR4 has on our targets, the day it comes out (planned 2 December 2026).

    .venv/bin/python scripts/gaia_dr4_fetch.py                     # DR4 (exits with code 2 if not released yet)
    .venv/bin/python scripts/gaia_dr4_fetch.py --release "Gaia DR3" --schema gaiadr3 --epoch 2016.0 --out results/gaia_dr3
    .venv/bin/python scripts/gaia_dr4_fetch.py --summary-only       # redo the summary from the saved files

Targets: samples/gaia_dr4_targets.csv (name, kic, gaia_dr3, ra, dec, pmra, pmdec, kind, note): the
single-transit candidates, the control Kepler-456 (companion > 30 M_Jup) and two long-period
eclipsing stars.

Steps (ESA Gaia archive; every query is an asynchronous job, retried with growing pauses,
because the archive rejects synchronous jobs when it is busy and will be busy on release day):
1. Is the release out? Its schema must be listed in tap_schema.schemas.
2. Gaia DR3 -> DR4 source ids: a <schema>.dr3_neighbourhood-like table if there is one (found by
   name), else a 1.5" cone around the DR3 position moved by the proper motion, brightest match.
3. Every table of the schema that has a source_id column and matches --tables (gaia_source,
   non-single-star solutions, epoch astrometry/photometry, RVS epoch parameters, variability,
   astrophysical parameters): SELECT * ... WHERE source_id IN (...), one CSV per table.
   The tables and columns are discovered from tap_schema, as the final DR4 contents are only
   fixed at release.
4. DataLink products (astroquery Gaia.load_data, retrieval_type ALL): epoch photometry, epoch
   astrometry, RVS epoch spectra and parameters, ... as files in <out>/datalink/.
5. summary.md per target: RUWE and astrometric excess noise, non-single-star solutions found,
   number of epoch astrometry / photometry / RV rows, RV scatter against the errors (chi2 and
   p of a constant; the DR3 RV-variability flag), transit candidates (vari_planetary_transit), and what each means for us.
"""
import argparse
import os
import re
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = (r"gaia_source$|nss_(?!orbital_alternative)|epoch|rvs_|vari_planetary|vari_summary|vari_eclipsing"
          r"|vari_rad_vel|vari_rotation|astrophysical_parameters$|all_source_(astrometry|rvs|flags)$"
          r"|exoplanet_candidates|rv_constrained")


def gaia():
    import warnings
    warnings.filterwarnings("ignore")
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    return Gaia


def query(G, adql, tries=8, wait=60):
    """Asynchronous ADQL job with retries (60 s, 2, 4, ... up to 30 min between tries)."""
    for k in range(tries):
        try:
            return G.launch_job_async(adql, verbose=False).get_results().to_pandas()
        except Exception as err:                                 # noqa: BLE001
            msg = str(err).splitlines()[0][:200]
            if k == tries - 1 or "Invalid size specifier" in msg:      # astroquery cannot parse that column: no use retrying
                raise
            pause = min(wait * 2**k, 1800)
            print(f"    archive: {msg} -> retry in {pause} s", flush=True)
            time.sleep(pause)


def released(G, schema):
    s = query(G, "SELECT schema_name FROM tap_schema.schemas")
    return schema in set(s.iloc[:, 0].str.strip())


def schema_tables(G, schema):
    c = query(G, f"SELECT table_name, column_name FROM tap_schema.columns WHERE table_name LIKE '{schema}.%'")
    c.columns = ["table", "column"]
    return c


def crossmatch(G, schema, tg, cols, epoch):
    """DR3 source_id -> source_id of this release."""
    if schema == "gaiadr3":
        return dict(zip(tg.gaia_dr3.astype(int), tg.gaia_dr3.astype(int)))
    out = {}
    nb = cols[cols.table.str.contains("dr3_neighbourhood")]
    if len(nb):
        t = nb.table.iloc[0]
        cc = list(nb.column[nb.table == t])
        c3 = next((c for c in cc if "dr3" in c and "source_id" in c), None)
        c4 = next((c for c in cc if c != c3 and "source_id" in c), None)
        if c3 and c4:
            ids = ",".join(tg.gaia_dr3.astype(str))
            m = query(G, f"SELECT * FROM {t} WHERE {c3} IN ({ids})")
            dist = next((c for c in m.columns if "distance" in c), None)
            if dist:
                m = m.sort_values(dist)
            for _, r in m.drop_duplicates(c3).iterrows():
                out[int(r[c3])] = int(r[c4])
    for _, r in tg.iterrows():                                   # cone fallback
        if int(r.gaia_dr3) in out:
            continue
        dt = epoch - 2016.0
        ra = r.ra + r.pmra * dt / 3.6e6 / np.cos(np.radians(r.dec))
        dec = r.dec + r.pmdec * dt / 3.6e6
        m = query(G, f"SELECT source_id, phot_g_mean_mag FROM {schema}.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), "
                     f"CIRCLE({ra},{dec},{1.5 / 3600})) ORDER BY phot_g_mean_mag")
        if len(m):
            out[int(r.gaia_dr3)] = int(m.source_id.iloc[0])
    return out


def fetch_tables(G, schema, cols, ids, out, pattern):
    have = cols.groupby("table").column.apply(set)
    todo = [t for t, c in have.items() if "source_id" in c and re.search(pattern, t.split(".")[-1])]
    got = {}
    for t in sorted(todo):
        f = out / "tables" / f"{t.split('.')[-1]}.csv"
        if f.exists():
            got[t] = pd.read_csv(f)
            continue
        where = f"WHERE source_id IN ({','.join(map(str, ids))})"
        try:
            d = query(G, f"SELECT * FROM {t} {where}")
        except Exception as err:                                 # noqa: BLE001
            bad = re.search(r"in field '([^']+)'", str(err))
            if not (bad and "Invalid size specifier" in str(err)):
                print(f"  {t}: failed ({str(err)[:120]})", flush=True)
                continue
            keep = [c for c in sorted(have[t]) if c != bad.group(1)]       # drop the column astroquery cannot read
            d = query(G, f"SELECT {', '.join(keep)} FROM {t} {where}")
            print(f"  {t}: column {bad.group(1)} left out (astroquery cannot parse it)", flush=True)
        f.parent.mkdir(parents=True, exist_ok=True)
        d.to_csv(f, index=False)
        got[t] = d
        print(f"  {t}: {len(d)} rows", flush=True)
    return got


def fetch_datalink(G, release, ids, out):
    d = out / "datalink"
    d.mkdir(parents=True, exist_ok=True)
    if any(d.iterdir()):
        return
    here = os.getcwd()
    for k in range(6):
        try:
            os.chdir(d)                  # astroquery >= 0.4.8 ignores output_file and writes datalink_output_<time>.zip here
            res = G.load_data(ids=[str(i) for i in ids], data_release=release, retrieval_type="ALL",
                              data_structure="INDIVIDUAL", format="csv", dump_to_file=True,
                              overwrite_output_file=True)
            break
        except Exception as err:                                 # noqa: BLE001
            pause = min(60 * 2**k, 1800)
            print(f"  datalink: {' '.join(str(err).split())[:80]} -> retry in {pause} s", flush=True)
            time.sleep(pause)
        finally:
            os.chdir(here)
    else:
        print("  datalink: the server did not answer; run the script again later (tables are kept)", flush=True)
        return
    zips = [z for z in d.glob("*.zip") if zipfile.is_zipfile(z)]
    for z in zips:
        zipfile.ZipFile(z).extractall(d)
    if not zips and isinstance(res, dict):                                  # some astroquery versions return tables
        for key, tabs in res.items():
            for i, tb in enumerate(tabs):
                tb.to_pandas().to_csv(d / f"{Path(key).stem}_{i}.csv", index=False)
    print(f"  datalink: {sum(1 for _ in d.rglob('*') if _.is_file())} files", flush=True)


def col(d, *names):
    return next((c for c in names if c in d.columns), None)


def summarise(tg, xm, out, release):
    tabs = {p.stem: pd.read_csv(p) for p in sorted((out / "tables").glob("*.csv"))}
    dl = [p for p in (out / "datalink").rglob("*") if p.is_file() and p.suffix in (".csv", ".ecsv", ".xml", ".vot")]
    lines = [f"# {release}: what it says about our targets", "",
             f"*Made by `scripts/gaia_dr4_fetch.py` on {time.strftime('%Y-%m-%d')}.*", ""]
    for _, r in tg.iterrows():
        sid = xm.get(int(r.gaia_dr3))
        lines += [f"## {r['name']} ({r.kind})", "", f"{r.note}. Gaia DR3 {r.gaia_dr3} -> {release} {sid}.", ""]
        if sid is None:
            lines += ["No match in this release.", ""]
            continue
        g = tabs.get("gaia_source")
        if g is not None and (g.source_id == sid).any():
            s = g[g.source_id == sid].iloc[0]
            bits = [f"{c} = {s[c]:.3g}" for c in ("phot_g_mean_mag", "parallax", "ruwe", "astrometric_excess_noise",
                                                   "astrometric_excess_noise_sig", "ipd_frac_multi_peak",
                                                   "radial_velocity", "rv_chisq_pvalue", "rv_amplitude_robust")
                    if c in s.index and pd.notna(s[c])]
            if "non_single_star" in s.index:
                bits.append(f"non_single_star = {s['non_single_star']}")
            lines += ["- gaia_source: " + ", ".join(bits)]
            # Gaia DR3 RV-variability criterion (Katz et al. 2023): p < 0.01, gof > 4, >= 10 transits
            if all(c in s.index for c in ("rv_chisq_pvalue", "rv_renormalised_gof", "rv_nb_transits")) \
                    and pd.notna(s.rv_chisq_pvalue):
                var = s.rv_chisq_pvalue < 0.01 and s.rv_renormalised_gof > 4 and s.rv_nb_transits >= 10
                lines += [f"- {'**RV variable**' if var else 'RV constant'} by the Gaia criterion (p {s.rv_chisq_pvalue:.2g}, "
                          f"gof {s.rv_renormalised_gof:.1f}, {int(s.rv_nb_transits)} transits, amplitude "
                          f"{s.rv_amplitude_robust:.1f} km/s, RV error {s.radial_velocity_error:.2f} km/s)"]
        for name, d in tabs.items():
            if name == "gaia_source" or "source_id" not in d.columns:
                continue
            m = d[d.source_id == sid]
            if not len(m):
                continue
            if name.startswith("nss_"):
                keys = [c for c in ("nss_solution_type", "period", "period_error", "eccentricity", "semi_amplitude_primary",
                                    "a_thiele_innes", "significance", "goodness_of_fit") if c in m.columns]
                lines += [f"- **{name}**: " + "; ".join(", ".join(f"{k} = {x[k]}" for k in keys) for _, x in m.iterrows())]
            elif "rvs" in name and "epoch" in name or name.startswith("rvs_epoch"):
                v, e = col(m, "radial_velocity", "rv"), col(m, "radial_velocity_error", "rv_error")
                txt = f"- {name}: {len(m)} epochs"
                if v and e and len(m) > 2:
                    vv, ee = m[v].astype(float), m[e].astype(float)
                    w = 1 / ee**2
                    mu = np.sum(w * vv) / np.sum(w)
                    chi = float(np.sum(((vv - mu) / ee) ** 2))
                    from scipy import stats
                    txt += (f", scatter {vv.std():.2f} km/s (median error {ee.median():.2f}), chi2 {chi:.1f}/{len(m) - 1}, "
                            f"p(constant) {stats.chi2.sf(chi, len(m) - 1):.3g}")
                lines += [txt]
            elif name == "vari_planetary_transit":
                lines += [f"- **vari_planetary_transit**: {len(m)} rows: " + m.iloc[0].to_dict().__repr__()[:400]]
            else:
                lines += [f"- {name}: {len(m)} rows"]
        mine = [p.name for p in dl if str(sid) in p.name]
        if mine:
            lines += [f"- DataLink files: {', '.join(sorted(mine))}"]
        lines += [""]
    lines += ["## How to read it", "",
              "- A non-single-star orbit or acceleration, or RV epochs far from constant: a massive companion "
              "(brown dwarf or star). For a single-transit candidate this would make it not a planet, or show a third body.",
              "- Nothing: no companion above the Gaia limit (roughly a few Jupiter masses at ~1 AU for KIC 10556420 at "
              "185 pc, a low-mass star for KIC 9775416 at 545 pc); the planet explanation stays.",
              "- Epoch photometry is too sparse and too noisy (~1 mmag per transit) to catch a 300-600 ppm transit; look "
              "at it only for a deep eclipse (KIC 3346436, KIC 10473003).",
              "- The control Kepler-456 (companion > 30 M_Jup) shows what a detection looks like at this distance.", ""]
    (out / "summary.md").write_text("\n".join(lines))
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default=str(ROOT / "samples" / "gaia_dr4_targets.csv"))
    ap.add_argument("--release", default="Gaia DR4")
    ap.add_argument("--schema", default="gaiadr4")
    ap.add_argument("--epoch", type=float, default=2017.5, help="reference epoch of the release positions")
    ap.add_argument("--out", default=str(ROOT / "results" / "gaia_dr4"))
    ap.add_argument("--tables", default=TABLES)
    ap.add_argument("--no-datalink", action="store_true")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    tg = pd.read_csv(a.targets)
    xm_file = out / "crossmatch.csv"
    if a.summary_only:
        xm = dict(pd.read_csv(xm_file).values)
        summarise(tg, xm, out, a.release)
        return 0
    G = gaia()
    if not released(G, a.schema):
        print(f"{a.release}: schema {a.schema} is not in the archive yet")
        return 2
    cols = schema_tables(G, a.schema)
    print(f"{a.release}: {cols.table.nunique()} tables in {a.schema}", flush=True)
    cols.to_csv(out / "schema_columns.csv", index=False)
    xm = crossmatch(G, a.schema, tg, cols, a.epoch)
    pd.DataFrame(list(xm.items()), columns=["gaia_dr3", "source_id"]).to_csv(xm_file, index=False)
    print(f"matched {len(xm)} of {len(tg)} targets", flush=True)
    fetch_tables(G, a.schema, cols, list(xm.values()), out, a.tables)
    if not a.no_datalink:
        fetch_datalink(G, a.release, list(xm.values()), out)
    summarise(tg, xm, out, a.release)
    return 0


if __name__ == "__main__":
    sys.exit(main())
