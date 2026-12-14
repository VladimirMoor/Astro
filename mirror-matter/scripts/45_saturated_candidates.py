"""Bondi-nugget hypothesis, part 5: the Gaia DR4 sources that sit where saturated nuggets should be.

Region: union of the counting boxes (|dBP-RP| < 0.2, |dM_G| < 0.5) around every saturated model point of scripts 41
and 44 (both saturation brackets, disk and halo, rho_core 0.01-100, ages 1 and 10 Gyr). Sample: Gaia DR4, 100 pc, the
same quality cuts as the limits (02_select.quality / script 27). DR3 ids come from gaiadr4.dr3_neighbourhood and are
used to look the objects up in SIMBAD (Harvard mirror, as in script 29).
Outputs: data/saturated_region_dr4.fits (all sources), data/saturated_region.csv (with SIMBAD),
         data/saturated_followup.csv, data/saturated_region_summary.csv, figures/saturated_candidates.png
"""
import io
import os
import sys
import time

import matplotlib
import numpy as np
import pandas as pd
import requests
from astropy.table import Table, vstack

matplotlib.use("Agg")
import matplotlib.pyplot as plt

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD = "https://simbad.harvard.edu/simbad/sim-tap/sync"
SID_MAX, N = 12 * 4**12 * 2**35, 64
DBR, DMG = 0.2, 0.5
Q = """SELECT g.source_id, g.ra, g.dec, g.parallax, g.parallax_over_error, g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp,
       g.ruwe, g.phot_variable_flag, g.teff, g.logg, n.dr3_source_id
FROM gaiadr4.gaia_source AS g
LEFT OUTER JOIN gaiadr4.dr3_neighbourhood AS n ON n.source_id = g.source_id AND n.probable_match = 'true'
WHERE g.source_id >= {lo} AND g.source_id < {hi}
  AND g.parallax > 10 AND g.parallax_over_error > 10
  AND g.phot_bp_mean_flux_over_error > 10 AND g.phot_rp_mean_flux_over_error > 10 AND g.astrometric_excess_noise < 1
  AND g.blended = 0 AND g.unreliable_astrometry = 'false' AND g.unreliable_g_photometry = 'false'
  AND g.bp_rp > {b0} AND g.bp_rp < {b1}
  AND g.parallax * POWER(10, (g.phot_g_mean_mag - 10 - {a} * g.bp_rp - {b}) / 5.0) > 1
  AND g.parallax * POWER(10, (g.phot_g_mean_mag - 10 - {m1}) / 5.0) < 1"""
# M_G cuts are written without LOG10: the archive evaluates it on negative parallaxes before the parallax cut.


def locus():
    S = pd.read_csv("data/saturation.csv")
    S = S[S.L_heat > 1.001 * S.L]
    E = pd.read_csv("data/bondi_emulator.csv")
    E = E[E.saturated]
    P = pd.concat([S[["MG", "BR", "rho_core"]].assign(bracket=S.bracket.values),
                   E[["MG", "BR", "rho_core"]].assign(bracket=np.where(E.L_cap == 1.0, "thermostat", "cap 0.1 Lsun"))])
    P = P[np.isfinite(P.MG) & (P.MG < 20)].drop_duplicates(["MG", "BR"]).reset_index(drop=True)
    return P


def tap(url, adql, timeout=(20, 150), tries=4):
    err = ""
    for k in range(tries):
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql), timeout=timeout)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except (requests.RequestException, pd.errors.ParserError) as e:
            err = str(e)[:200]
            time.sleep(5 * (k + 1))
    raise RuntimeError(err)


def fetch(P):
    a = 3.0
    b = float(np.min(np.minimum(P.MG - DMG - a * (P.BR - DBR), P.MG - DMG - a * (P.BR + DBR)))) - 0.01
    par = dict(a=a, b=round(b, 3), b0=round(P.BR.min() - DBR, 3), b1=round(P.BR.max() + DBR, 3), m1=round(P.MG.max() + DMG, 3))
    print("server-side cut:", par)
    os.makedirs("data/chunks", exist_ok=True)

    def chunk(lo, hi, depth=0):
        leaf = f"data/chunks/satreg_leaf_{lo}_{hi}.csv"     # cache every piece, so a restart loses nothing
        if os.path.exists(leaf):
            return pd.read_csv(leaf)
        try:   # anonymous jobs (sync and async) are cut at 60 s by the archive: fail fast and split instead
            d = tap(GAIA, Q.format(lo=lo, hi=hi, **par), timeout=(20, 75), tries=1 if depth < 6 else 3)
            d.to_csv(leaf, index=False)
            return d
        except RuntimeError as e:
            print(f"  split {lo}-{hi} (depth {depth}): {str(e)[:60]}", flush=True)
            if depth >= 6:
                raise RuntimeError(f"chunk {lo}-{hi}: {e}")
            mid = (lo + hi) // 2
            return pd.concat([chunk(lo, mid, depth + 1), chunk(mid, hi, depth + 1)])

    def one(i):
        f = f"data/chunks/satreg_{i:03d}.csv"
        if not os.path.exists(f):
            chunk(SID_MAX * i // N, SID_MAX * (i + 1) // N).to_csv(f, index=False)
            print(f"chunk {i + 1}/{N} done", flush=True)
        return pd.read_csv(f)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as ex:
        parts = [d for d in ex.map(one, range(N)) if len(d)]
    T = pd.concat(parts, ignore_index=True)
    T.columns = [c.lower() for c in T.columns]
    T["MG"] = T.phot_g_mean_mag + 5 * np.log10(T.parallax) - 10
    return T


def in_region(T, P):
    mg, br = T.MG.values[:, None], T.bp_rp.values[:, None]
    hit = (np.abs(br - P.BR.values[None]) < DBR) & (np.abs(mg - P.MG.values[None]) < DMG)
    T = T[hit.any(1)].copy()
    hit = hit[hit.any(1)]
    # which mirror-core densities and which bracket a source is compatible with
    T["rho_cores"] = [",".join(f"{r:g}" for r in sorted(set(P.rho_core.values[h]))) for h in hit]
    T["thermostat"] = [bool(np.any(P.bracket.values[h] == "thermostat")) for h in hit]
    return T


def simbad(T):
    """Positional match (3", position moved back to J2000 with the DR4 proper motion), nearest object. The Harvard
    SIMBAD mirror's identifier table misses most 'Gaia DR3 ...' names (a name lookup matched only ~35% of objects that
    a cone search finds), so identifiers are not used."""
    import pyvo
    svc = pyvo.dal.TAPService("https://simbad.harvard.edu/simbad/sim-tap")
    dt = 2000.0 - 2017.5
    U = T[["source_id", "ra", "dec", "pmra", "pmdec"]].copy()
    U["ra2000"] = U.ra + U.pmra / 3.6e6 / np.cos(np.radians(U.dec)) * dt
    U["dec2000"] = U.dec + U.pmdec / 3.6e6 * dt
    out = []
    for k in range(0, len(U), 1000):
        u = Table.from_pandas(U[["source_id", "ra2000", "dec2000"]].iloc[k:k + 1000])
        for tr in range(4):
            try:
                r = svc.run_sync("""SELECT u.source_id, b.main_id, b.otype, b.sp_type, b.sp_bibcode, b.nbref,
                    DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', u.ra2000, u.dec2000)) * 3600 AS sep
                    FROM TAP_UPLOAD.u AS u JOIN basic AS b
                    ON CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', u.ra2000, u.dec2000, 3. / 3600)) = 1""",
                                 uploads={"u": u}).to_table().to_pandas()
                break
            except Exception as e:
                print("  SIMBAD retry", tr + 1, str(e)[:100], flush=True)
                time.sleep(10 * (tr + 1))
        else:
            raise RuntimeError("SIMBAD upload failed")
        out.append(r)
        print(f"SIMBAD {min(k + 1000, len(U))}/{len(U)}", flush=True)
    s = pd.concat(out, ignore_index=True)
    for c in ("main_id", "otype", "sp_type", "sp_bibcode"):
        s[c] = s[c].astype(str).replace({"": np.nan, "nan": np.nan, "--": np.nan})
    return s.sort_values("sep").drop_duplicates("source_id")


def classify(r):
    ot, sp = str(r.otype), str(r.sp_type)
    if ot in ("nan", ""):
        return "not in SIMBAD"
    if ot in ("CV*", "CataclyV*", "No*", "Nova", "DN*", "AM*", "XB*", "LXB", "HXB", "Sy*", "Symbiotic*"):
        return "cataclysmic / interacting"
    if sp.startswith("sd") or ot in ("HS*", "HotSubdwarf"):
        return "hot subdwarf"
    if sp.startswith("D") or ot in ("WD*", "WhiteDwarf", "WD?", "WhiteDwarf_Candidate"):
        if ot in ("WD?", "WhiteDwarf_Candidate") and not sp.startswith("D"):
            return "white dwarf candidate (no spectrum)"
        return "white dwarf"
    if ot in ("SB*", "EB*", "**", "El*", "RS*", "BY*", "EclBin", "SB", "EllipVar"):
        return "binary"
    if sp not in ("nan", ""):
        return "star with spectral type"
    return "star, no spectral type"


if __name__ == "__main__":
    P = locus()
    print(f"{len(P)} saturated model points: M_G {P.MG.min():.1f}..{P.MG.max():.1f}, BP-RP {P.BR.min():.2f}..{P.BR.max():.2f}")
    T = fetch(P)
    print("downloaded:", len(T))
    T = in_region(T, P)
    print("in the saturated-nugget region:", len(T), "; with a DR3 match:", int(T.dr3_source_id.notna().sum()))
    Table.from_pandas(T).write("data/saturated_region_dr4.fits", overwrite=True)
    s = simbad(T)
    D = T.merge(s, on="source_id", how="left")
    D["cls"] = D.apply(classify, axis=1)
    D["zone"] = np.where(D.MG < 12, "gap (M_G < 12)", "white-dwarf sequence (M_G >= 12)")
    D["dr3_source_id"] = D.dr3_source_id.astype("Int64")
    D.to_csv("data/saturated_region.csv", index=False)
    pd.set_option("display.width", 250)
    print(pd.crosstab(D.cls, D.zone, margins=True).to_string())
    print("\nSIMBAD otype counts:")
    print(D.otype.fillna("-").value_counts().head(25).to_string())
    # follow-up list: everything not explained by a spectroscopic classification
    D["part"] = np.where(D.MG >= 12, "WD sequence", np.where(D.bp_rp < 0.5, "hot gap", "near main sequence"))
    known = D.cls.isin(["white dwarf", "hot subdwarf", "cataclysmic / interacting"])
    U = D[~known].copy()
    comp = U.main_id.astype(str).str.strip().str.match(r".*\d[ ]*B$")
    U["priority"] = np.select(
        [(U.part == "hot gap") & (U.ruwe < 1.4) & ~comp,
         (U.part == "hot gap"),
         (U.part == "near main sequence") & (U.ruwe < 1.4) & U.sp_type.isna(),
         (U.part == "WD sequence") & (U.ruwe < 1.4)],
        [1, 2, 3, 4], 5)
    U = U.sort_values(["priority", "MG"])
    U.to_csv("data/saturated_followup.csv", index=False)
    D.groupby(["part", "cls"]).size().rename("n").to_csv("data/saturated_region_summary.csv")
    print("\nby part of the region:")
    print(pd.crosstab(D.cls, D.part, margins=True).to_string())
    print("\nfollow-up list by priority (1: hot gap, single-star astrometry, not a companion; 2: other hot gap;"
          " 3: near-MS RUWE<1.4 without spectral type; 4: WD sequence RUWE<1.4; 5: rest):")
    print(U.priority.value_counts().sort_index().to_string())
    print(U[U.priority <= 2][["source_id", "phot_g_mean_mag", "MG", "bp_rp", "parallax", "ruwe", "main_id", "otype", "sp_type",
                              "nbref", "rho_cores", "priority"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    fig, ax = plt.subplots(figsize=(8, 8))
    for c, col in [("white dwarf", "tab:blue"), ("white dwarf candidate (no spectrum)", "tab:cyan"), ("hot subdwarf", "tab:red"),
                   ("cataclysmic / interacting", "tab:purple"), ("binary", "tab:olive"), ("star with spectral type", "tab:green"),
                   ("star, no spectral type", "k"), ("not in SIMBAD", "tab:orange")]:
        g = D[D.cls == c]
        ax.scatter(g.bp_rp, g.MG, s=10 if c.startswith("white dwarf") else 26, color=col, label=f"{c} ({len(g)})",
                   alpha=0.4 if c == "white dwarf" else 0.9)
    for br, ls in [("thermostat", "-"), ("conduction", "--")]:
        q = P[P.bracket == br].sort_values("MG")
        ax.plot(q.BR, q.MG, ".", ms=2, color="grey")
    ax.invert_yaxis(); ax.set_xlabel("BP−RP"); ax.set_ylabel("M_G"); ax.legend(fontsize=8)
    ax.set_title("Gaia DR4 (100 pc) sources in the saturated-nugget region; grey: model points")
    plt.tight_layout(); plt.savefig("figures/saturated_candidates.png", dpi=120)
    print("saved figures/saturated_candidates.png")
