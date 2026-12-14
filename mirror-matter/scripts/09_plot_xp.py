"""Plot DR4 XP spectra of the top H-alpha-index objects."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table
base = sys.argv[1] if len(sys.argv) > 1 else "dr3_subwd"
lines = Table.read(f"data/{base}_xp_lines.fits"); lines.sort("ha_sn", reverse=True)
specs = {int(s[0]): s for s in np.load(f"data/{base}_xp_spectra.npy", allow_pickle=True)}
cat = Table.read(f"data/{base}.fits"); info = {int(r["source_id"]): r for r in cat}
n = int(sys.argv[2]) if len(sys.argv) > 2 else 6
fig, axes = plt.subplots(n, 1, figsize=(8, 2.2 * n), sharex=True)
for ax, row in zip(axes, lines[:n]):
    _, wl, fl, er = specs[int(row["input_id"])]
    ax.fill_between(wl, fl - er, fl + er, color="0.8"); ax.plot(wl, fl, "k", lw=1)
    for l in (486.1, 656.3): ax.axvline(l, color="r", ls=":", lw=0.8)
    r = info[int(row["input_id"])]
    ax.set_title(f"{row['input_id']}  BP-RP={r['bp_rp']:.2f} M_G={r['MG']:.2f}  Hα S/N={row['ha_sn']:.1f} EW={row['ha_ew_nm']:.1f} nm", fontsize=8)
axes[-1].set_xlabel("λ, nm"); plt.tight_layout(); plt.savefig(f"figures/xp_top_{base}.png", dpi=110)
print("saved")
