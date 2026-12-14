"""Find archival optical spectra (DESI DR1, SDSS DR19, LAMOST DR9 LRS) for the DR4 sub-WD objects."""
import time, json, numpy as np, requests, pyvo
from astropy.table import Table

t = Table.read("data/dr4_subwd.fits")
dr3 = [int(x) for x in t["dr3_source_id"] if x > 0]

# --- DESI DR1 (Data Lab): Gaia DR3 source_id cross-match table -> zpix
d = pyvo.dal.TAPService("https://datalab.noirlab.edu/tap")
ids = ",".join(map(str, dr3))
cols = [c for c in d.search("SELECT column_name FROM tap_schema.columns WHERE table_name='desi_dr1.zpix'")["column_name"]]
want = [c for c in ["targetid", "survey", "program", "healpix", "spectype", "subtype", "z", "zwarn", "tsnr2_lrg", "coadd_exptime"] if c in cols]
q = f"""SELECT x.id2 AS dr3_source_id, x.distance, {', '.join('z.' + c for c in want)}
        FROM desi_dr1.x1p5__zpix__gaia_dr3__gaia_source x JOIN desi_dr1.zpix z ON z.id = x.id1
        WHERE x.id2 IN ({ids})"""
import os, sys
if "--skip-desi" in sys.argv and os.path.exists("data/spec_desi_dr1.fits"):
    desi = Table.read("data/spec_desi_dr1.fits")
else:
    desi = d.search(q).to_table()
desi.write("data/spec_desi_dr1.fits", overwrite=True)
print("DESI DR1:", len(desi), "spectra for", len(set(desi["dr3_source_id"])), "objects")
if len(desi): desi.pprint(max_lines=40, max_width=200)

# --- LAMOST DR9 LRS: skipped. Its limit (G ~ 17.8) is far brighter than these objects (G ~ 19-20.7),
# and the positional join in the Gaia archive times out for anonymous users.

# --- SDSS DR19 (SkyServer SQL), Gaia position propagated to 2010.0, 3" radius
def sdss(sql, tries=5):
    for k in range(tries):
        try:
            r = requests.get("https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch",
                             params={"cmd": sql, "format": "json"}, timeout=90)
            if r.status_code == 200:
                return r.json()[0]["Rows"]
        except Exception:
            pass
        time.sleep(3 * (k + 1))
    return None
rows, fails = [], 0
for r in t:
    dt = 2010.0 - 2017.5
    ra = r["ra"] + r["pmra"] * dt / 3.6e6 / np.cos(np.radians(r["dec"])); de = r["dec"] + r["pmdec"] * dt / 3.6e6
    res = sdss(f"SELECT s.specobjid, s.plate, s.mjd, s.fiberid, s.run2d, s.class, s.subclass, s.z, s.sn_median_all, n.distance "
               f"FROM dbo.fGetNearbySpecObjEq({ra:.7f},{de:.7f},0.05) n JOIN specobj s ON s.specobjid=n.specobjid")
    if res is None: fails += 1; continue
    for x in res:
        x["source_id"] = int(r["source_id"]); rows.append(x)
sd = Table(rows=rows) if rows else Table()
if len(sd): sd.write("data/spec_sdss_dr19.fits", overwrite=True); sd.pprint(max_width=200)
print("SDSS DR19:", len(sd), "spectra; failed queries:", fails)
