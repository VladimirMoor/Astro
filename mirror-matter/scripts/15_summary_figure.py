"""Summary CMD for DR4: WD sequence, sub-WD objects (confirmed from DR3 / new in DR4), Howe+ box, fitted sequence."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table
sys.path.insert(0, "scripts")
sel = __import__("importlib").import_module("02_select"); s6 = __import__("importlib").import_module("06_subwd_dr3")
t = sel.load("dr4"); q = sel.quality(t, "dr4"); p = s6.wd_seq_fit(t, q)
sub = Table.read("data/dr4_subwd.fits"); new = set(int(x) for x in Table.read("data/dr4_subwd_new.fits")["source_id"])
isnew = np.array([int(x) in new for x in sub["source_id"]])
fig, ax = plt.subplots(figsize=(7, 7))
ax.scatter(t["bp_rp"][q], t["MG"][q], s=1, c="0.6", rasterized=True, label=f"DR4, 100 pc, quality ({q.sum()})")
ax.scatter(sub["bp_rp"][~isnew], sub["MG"][~isnew], s=14, c="tab:red", label=f"below WD seq., confirmed from DR3 ({(~isnew).sum()})")
ax.scatter(sub["bp_rp"][isnew], sub["MG"][isnew], s=14, c="tab:orange", marker="s", label=f"below WD seq., new in DR4 ({isnew.sum()})")
x = np.linspace(-0.8, 2.6, 10)
ax.plot(x, np.polyval(p, x), "k-", lw=1, label="WD sequence fit"); ax.plot(x, np.polyval(p, x) + 1, "k--", lw=1, label="+1 mag (selection)")
ax.add_patch(plt.Rectangle((1.61, 17), 0.95, 5, fill=False, ec="b", ls=":", lw=1.5, label="Howe+2022 box (0 in DR4)"))
ax.set_xlim(-0.8, 3.2); ax.set_ylim(19, 13.8); ax.set_xlabel("BP − RP"); ax.set_ylabel("M_G")
ax.set_title("Gaia DR4: no Hα emission (XP), no eROSITA counterparts"); ax.legend(fontsize=8, loc="upper right")
plt.tight_layout(); plt.savefig("figures/summary_dr4_cmd.png", dpi=130); print("saved")
