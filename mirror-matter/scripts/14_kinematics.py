"""Tangential velocities of sub-WD objects vs the normal WD-sequence control (DR4)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table
sys.path.insert(0, "scripts")
sel = __import__("importlib").import_module("02_select"); s6 = __import__("importlib").import_module("06_subwd_dr3")
t = sel.load("dr4"); q = sel.quality(t, "dr4"); p = s6.wd_seq_fit(t, q)
c, M = np.asarray(t["bp_rp"]), np.asarray(t["MG"]); d = M - np.polyval(p, c)
vt = 4.74047 * np.hypot(np.asarray(t["pmra"]), np.asarray(t["pmdec"])) / np.asarray(t["parallax"])
sub = q & (c > -0.8) & (c < 2.6) & (d > 1.0)
ctl = q & (c > 0.3) & (c < 1.7) & (np.abs(d) < 0.5)
for name, m in [("sub-WD", sub), ("WD control", ctl)]:
    v = vt[m]
    print(f"{name:10s} N={m.sum():5d}  median v_t={np.median(v):5.0f} km/s  "
          f"frac v_t>100: {np.mean(v > 100):.2f}  frac v_t>200: {np.mean(v > 200):.2f}")
from scipy.stats import ks_2samp
print("KS test sub-WD vs control:", ks_2samp(vt[sub], vt[ctl]))
plt.figure(figsize=(6, 4))
b = np.linspace(0, 400, 41)
plt.hist(vt[ctl], b, density=True, histtype="step", color="k", label=f"WD control ({ctl.sum()})")
plt.hist(vt[sub], b, density=True, histtype="step", color="r", lw=2, label=f"sub-WD ({sub.sum()})")
plt.xlabel("v_tan, km/s"); plt.ylabel("density"); plt.legend(); plt.title("Gaia DR4, 100 pc")
plt.tight_layout(); plt.savefig("figures/vtan_subwd_vs_control.png", dpi=120)
