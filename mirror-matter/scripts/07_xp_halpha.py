"""Download Gaia DR4 mean XP spectra for a candidate list and measure an H-alpha line index.

Optically thin mirror-star nuggets (Armstrong et al. 2023, arXiv:2311.18086) are predicted to show
emission lines on a nebular continuum; cool / IR-faint white dwarfs should not. At XP resolution
only strong lines survive, so we measure the flux in a window around 656.3 nm relative to a
linear continuum from flanking windows, in units of the XP flux error (a crude S/N of the excess).

Usage: python scripts/07_xp_halpha.py data/dr3_subwd.fits [id_column]
"""
import os, sys, time, io
import numpy as np, requests
import pyvo
from astropy.table import Table
from astropy.io.votable import parse
import warnings; warnings.filterwarnings("ignore")
from gaiaxpy import calibrate

TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
DL = "https://gea.esac.esa.int/data-server/data"
os.makedirs("data/xp", exist_ok=True)

def dr4_ids(dr3_ids):
    ids = ",".join(str(int(x)) for x in dr3_ids)
    t = TAP.search(f"""SELECT dr3_source_id, source_id, angular_distance, probable_match
        FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})""").to_table()
    t = t[t["probable_match"].astype(bool)]
    return {int(a): int(b) for a, b in zip(t["dr3_source_id"], t["source_id"])}

def fetch_xp(sid):
    f = f"data/xp/{sid}.vot"
    if not os.path.exists(f):
        for k in range(4):
            try:
                r = requests.get(DL, params={"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "MEAN_SPECTRUM_XP",
                                             "LINKING_PARAMETER": "SOURCE_ID"}, timeout=120)
                if r.status_code == 200 and b"<VOTABLE" in r.content[:2000].upper():
                    open(f, "wb").write(r.content); break
            except requests.RequestException:
                pass
            time.sleep(3 * (k + 1))
        else:
            return None
    return parse(f).get_first_table().to_table()

def line_index(wl, fl, er, c=656.3, half=6.0, side=(15.0, 30.0)):
    """Excess flux in [c-half, c+half] over a linear continuum fitted in side bands; returns (EW_nm, S/N)."""
    inw = np.abs(wl - c) <= half
    sb = (np.abs(wl - c) >= side[0]) & (np.abs(wl - c) <= side[1])
    p = np.polyfit(wl[sb], fl[sb], 1); cont = np.polyval(p, wl)
    exc = np.sum((fl - cont)[inw]); err = np.sqrt(np.sum(er[inw] ** 2))
    ew = exc / np.mean(cont[inw]) * 1.0  # nm (1 nm sampling)
    return ew, exc / err

if __name__ == "__main__":
    cand = Table.read(sys.argv[1]); col = sys.argv[2] if len(sys.argv) > 2 else "source_id"
    is_dr4 = "dr4" in os.path.basename(sys.argv[1])
    m = {int(x): int(x) for x in cand[col]} if is_dr4 else dr4_ids(cand[col])
    rows, specs = [], []
    for i, (orig, sid) in enumerate(m.items()):
        t = fetch_xp(sid)
        if t is None or len(t) == 0:
            continue
        sp, wl = calibrate(t.to_pandas(), save_file=False)
        fl, er = np.asarray(sp.iloc[0]["flux"]), np.asarray(sp.iloc[0]["flux_error"])
        ew, sn = line_index(wl, fl, er)
        ewb, snb = line_index(wl, fl, er, c=486.1, half=5.0, side=(12.0, 25.0))
        rows.append((orig, sid, ew, sn, ewb, snb, int(t["bp_n_measurements"][0]), int(t["rp_n_measurements"][0])))
        specs.append((orig, wl, fl, er))
        print(f"{i+1}/{len(m)} {orig}: Ha EW={ew:+.2f} nm S/N={sn:+.1f} | Hb EW={ewb:+.2f} S/N={snb:+.1f}", flush=True)
    out = Table(rows=rows, names=["input_id", "dr4_source_id", "ha_ew_nm", "ha_sn", "hb_ew_nm", "hb_sn",
                                  "bp_n_meas", "rp_n_meas"])
    base = os.path.splitext(os.path.basename(sys.argv[1]))[0]
    out.write(f"data/{base}_xp_lines.fits", overwrite=True)
    np.save(f"data/{base}_xp_spectra.npy", np.array(specs, dtype=object), allow_pickle=True)
    print("emission candidates (Ha S/N > 5 and EW > 0):", int(np.sum((out["ha_sn"] > 5) & (out["ha_ew_nm"] > 0))))
