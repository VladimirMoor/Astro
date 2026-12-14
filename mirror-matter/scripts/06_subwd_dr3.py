"""Select DR3 'sub-white-dwarf' outliers and annotate them with GCNS (wd_prob, 2MASS/WISE)."""
import sys, numpy as np, pyvo
from astropy.table import Table, join
sys.path.insert(0, "scripts"); sel = __import__("importlib").import_module("02_select")

def wd_seq_fit(t, q):
    c, M = np.asarray(t["bp_rp"]), np.asarray(t["MG"])
    w = q & (c > 0.3) & (c < 1.7) & (M < 16.6) & (M > 14)
    p = np.polyfit(c[w], M[w], 1)
    for _ in range(3):
        r = M[w] - np.polyval(p, c[w]); k = np.abs(r) < 3 * np.std(r)
        p = np.polyfit(c[w][k], M[w][k], 1)
    return p

def subwd(t, q, p, delta=1.0):
    c, M = np.asarray(t["bp_rp"]), np.asarray(t["MG"])
    t["dM_below_wd"] = M - np.polyval(p, c)
    return q & (c > -0.8) & (c < 2.6) & (t["dM_below_wd"] > delta)

if __name__ == "__main__":
    t = sel.load("dr3"); q = sel.quality(t, "dr3"); p = wd_seq_fit(t, q)
    s = t[subwd(t, q, p)]
    print("WD-sequence fit M_G = %.3f*(BP-RP) + %.3f" % tuple(p), "; sub-WD:", len(s))
    ids = ",".join(str(x) for x in s["source_id"])
    tap = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
    g = tap.search(f"""SELECT source_id, wd_prob, gcns_prob, j_m_2mass, h_m_2mass, k_m_2mass,
        w1mpro_pm_wise, w2mpro_pm_wise FROM external.gaiaedr3_gcns_main_1 WHERE source_id IN ({ids})""").to_table()
    s = join(s, g, keys="source_id", join_type="left")
    s.sort("dM_below_wd", reverse=True)
    s.write("data/dr3_subwd.fits", overwrite=True)
    print("in GCNS:", (~s["wd_prob"].mask).sum() if hasattr(s["wd_prob"], "mask") else len(g),
          "; wd_prob>0.5:", int(np.sum(np.asarray(s["wd_prob"].filled(0) if hasattr(s["wd_prob"],"filled") else s["wd_prob"]) > 0.5)))
