"""2D histogram (BP-RP, M_G; 0.05 mag bins) of the Gaia DR4 100 pc sample BRIGHTER than M_G = 14, with the same quality
cuts as 02_select.quality(dr4). The faint sample of script 01 stops at M_G = 14, so model boxes reaching M_G < 14
need these counts (fixes an undercount in scripts 17 and 24). Aggregated server-side in 64 source_id chunks."""
import sys, time, numpy as np, pyvo
from astropy.table import Table, vstack
from concurrent.futures import ThreadPoolExecutor
g = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
SID_MAX = 12 * 4**12 * 2**35; N = 64; B = 0.05
Q = """SELECT FLOOR(bp_rp / {B}) AS ic, FLOOR((phot_g_mean_mag + 5 * LOG10(parallax) - 10) / {B}) AS im, COUNT(*) AS n
FROM gaiadr4.gaia_source
WHERE source_id >= {lo} AND source_id < {hi}
  AND parallax > 10 AND parallax_over_error > 10
  AND phot_bp_mean_flux_over_error > 10 AND phot_rp_mean_flux_over_error > 10 AND astrometric_excess_noise < 1
  AND blended = 0 AND unreliable_astrometry = 'false' AND unreliable_g_photometry = 'false'
  AND parallax * POWER(10, (phot_g_mean_mag - 24) / 5.0) <= 1
GROUP BY ic, im"""
def chunk(i, depth=0, lo=None, hi=None):
    lo = SID_MAX * i // N if lo is None else lo; hi = SID_MAX * (i + 1) // N if hi is None else hi
    for tr in range(4):
        try:
            return g.run_sync(Q.format(B=B, lo=lo, hi=hi)).to_table()
        except Exception as e:
            err = str(e); time.sleep(5 * (tr + 1))
    if depth < 3:
        mid = (lo + hi) // 2
        return vstack([chunk(i, depth + 1, lo, mid), chunk(i, depth + 1, mid, hi)])
    raise RuntimeError(f"chunk {i} failed: {err[:200]}")
with ThreadPoolExecutor(3) as ex:
    parts = list(ex.map(chunk, range(N)))
T = vstack([p for p in parts if len(p)])
# merge identical bins across chunks
key = np.array(T["ic"]).astype(int) * 100000 + np.array(T["im"]).astype(int)
u, inv = np.unique(key, return_inverse=True); n = np.bincount(inv, weights=np.asarray(T["n"]))
out = Table(dict(ic=u // 100000, im=u % 100000, n=n.astype(int)))
out["bp_rp_lo"] = out["ic"] * B; out["MG_lo"] = out["im"] * B; out.meta["BIN"] = B
out.write("data/dr4_100pc_bright_hist.fits", overwrite=True)
print("bins:", len(out), "sources:", int(out["n"].sum()))
