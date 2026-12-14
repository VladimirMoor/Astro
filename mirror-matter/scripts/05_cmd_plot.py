"""CMD of the faint 100 pc sample with the Howe et al. box, for DR3 and (if present) DR4."""
import os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "scripts")
from importlib import import_module
sel = import_module("02_select")

rels = [r for r in ["dr3", "dr4"] if os.path.exists(f"data/gaia_{r}_100pc_faint.fits")]
fig, axes = plt.subplots(1, len(rels), figsize=(6 * len(rels), 7), squeeze=False)
for ax, rel in zip(axes[0], rels):
    t = sel.load(rel); q = sel.quality(t, rel)
    ax.scatter(t["bp_rp"][~q], t["MG"][~q], s=0.3, c="0.85", rasterized=True, label="all (M_G>14, ϖ>10)")
    ax.scatter(t["bp_rp"][q], t["MG"][q], s=1.5, c="k", rasterized=True, label=f"quality ({q.sum()})")
    hb = sel.howe_box(t) & q
    ax.scatter(t["bp_rp"][hb], t["MG"][hb], s=40, facecolors="none", edgecolors="r", label=f"Howe box ({hb.sum()})")
    ax.add_patch(plt.Rectangle((1.61, 17), 0.95, 5, fill=False, ec="r", ls="--"))
    ax.set_xlim(-0.8, 5); ax.set_ylim(22, 13.8); ax.set_xlabel("BP − RP"); ax.set_ylabel("M_G")
    ax.set_title(f"Gaia {rel.upper()}, 100 pc"); ax.legend(loc="upper right", fontsize=8)
plt.tight_layout(); plt.savefig("figures/cmd_100pc.png", dpi=130)
print("saved figures/cmd_100pc.png")
