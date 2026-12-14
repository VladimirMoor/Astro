"""CMD: optically thick nugget models with the authors' (bolometric) M_G vs blackbody-recomputed Gaia M_G, over Gaia DR4 100 pc."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); sel = __import__("02_select")
t = sel.load("dr4"); q = sel.quality(t, "dr4")
d = pd.read_csv("data/models/thick/thick_photometry.csv"); d = d[np.isfinite(d.MG_bb)]
fig, axes = plt.subplots(1, 2, figsize=(14, 7), sharex=True, sharey=True)
for ax, (mg, br, title) in zip(axes, [("MG_auth", "BR_auth", "authors: M_G = 4.83 − 2.5 lg L, colour from Teff–colour fit"),
                                     ("MG_bb", "BR_bb", "this work: blackbody photosphere through Gaia passbands")]):
    ax.hexbin(np.asarray(t["bp_rp"])[q], np.asarray(t["MG"])[q], gridsize=200, bins="log", cmap="Greys", extent=(-1, 5, 0, 26))
    sc = ax.scatter(d[br], d[mg], c=np.log10(d["T"]), cmap="coolwarm", s=8, vmin=2.5, vmax=4.7)
    c = np.linspace(-0.5, 2.6, 10); ax.plot(c, 1.397 * c + 13.262, "g--", lw=1); ax.plot(c, 1.397 * c + 14.262, "g:", lw=1)
    ax.set_title(title, fontsize=10); ax.set_xlabel("BP − RP")
axes[0].set_ylabel("M_G"); axes[0].set_xlim(-1, 5); axes[0].set_ylim(26, 0)
fig.colorbar(sc, ax=axes, label="log10 T_photo [K]")
fig.suptitle("Optically thick nuggets (Cabral+2026, all ρ_core, τ_c > 10) on the Gaia DR4 100 pc CMD; green: WD sequence and +1 mag cut")
plt.savefig("figures/thick_nuggets_cmd.png", dpi=110, bbox_inches="tight"); print("saved")
