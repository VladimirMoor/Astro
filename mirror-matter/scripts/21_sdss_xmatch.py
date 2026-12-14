"""SDSS DR17 optical spectra (SDSS-I..IV: SDSS, SEGUE, BOSS, eBOSS) for the DR4 sub-WD objects, via NOIRLab Data Lab.
(SDSS-V spectra of DR19 are only on SkyServer, which was unreachable/timing out on 11.12.2026.)
20" cone around the Gaia DR4 position, then keep spectra whose fibre is within 2" of the position propagated with
the Gaia proper motion to the spectrum's MJD (high-PM white dwarfs move up to ~10" between epochs)."""
import time, numpy as np, pyvo
from astropy.table import Table, vstack
d = pyvo.dal.TAPService("https://datalab.noirlab.edu/tap")
t = Table.read("data/dr4_subwd.fits")
sel = []
for i, r in enumerate(t):
    q = (f"SELECT specobjid, plate, mjd, fiberid, run2d, survey, class, subclass, z, snmedian, ra, dec "
         f"FROM sdss_dr17.specobjall WHERE q3c_radial_query(ra, dec, {r['ra']:.7f}, {r['dec']:.7f}, {20/3600:.6f}) = 't'")
    for tr in range(5):
        try:
            res = d.search(q).to_table(); break
        except Exception as e:
            time.sleep(10 * (tr + 1))
    else:
        raise SystemExit(f"failed at {i}")
    if len(res):
        res["source_id"] = int(r["source_id"]); sel.append(res)
S = vstack(sel) if sel else Table()
print("cone (20\") matches:", len(S))
if len(S):
    sep = []
    for s in S:
        r = t[t["source_id"] == s["source_id"]][0]
        dt = 1858.877 + s["mjd"] / 365.25 - 2017.5
        ra = r["ra"] + r["pmra"] * dt / 3.6e6 / np.cos(np.radians(r["dec"])); de = r["dec"] + r["pmdec"] * dt / 3.6e6
        sep.append(3600 * np.hypot((s["ra"] - ra) * np.cos(np.radians(de)), s["dec"] - de))
    S["sep_pm_arcsec"] = sep
    S["source_id", "plate", "mjd", "fiberid", "survey", "class", "subclass", "z", "snmedian", "sep_pm_arcsec"].pprint(max_lines=-1, max_width=200)
    S = S[S["sep_pm_arcsec"] < 2.0]
    S.write("data/spec_sdss_dr17.fits", overwrite=True)
print(f"SDSS DR17: {len(S)} spectra within 2\" after PM correction, for {len(set(S['source_id'])) if len(S) else 0} objects")
