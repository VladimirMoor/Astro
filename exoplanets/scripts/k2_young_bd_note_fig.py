"""Figure for the short note on the K2 young-brown-dwarf transit search.

    .venv/bin/python scripts/k2_young_bd_note_fig.py

(a) median smallest detectable radius against period (best campaign per object, at the
    empirical threshold of its period range, 0.2-1 d or 1-40 d); (b) 90 % upper limit on the
    fraction of young brown dwarfs with a planet larger than R_p at P = 1-20 d (log-uniform), from N_eff with the injection-calibrated
    recovery. EVEREST for all 150 objects and for Upper Sco, PDCSAP for comparison.
Writes results/k2_young_bd/note/fig_limits.png and .pdf, and limits_vs_radius.csv.
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402
import k2_young_bd_inject as ki  # noqa: E402

RES = ROOT / "results" / "k2_young_bd"
OUT = RES / "note"
# first three slots of the validated categorical palette (dataviz skill), plus line styles
SERIES = [("EVEREST, all", "everest", None, "#2a78d6", "-"),
          ("EVEREST, Upper Sco", "everest", "USco", "#eb6834", "--"),
          ("PDCSAP, all", "pdcsap", None, "#1baf7a", ":")]
RADII = np.geomspace(1.5, 16, 24)


def usable(source):
    d = pd.read_csv((RES / "everest" if source == "everest" else RES) / "per_lc.csv",
                    dtype={"epic": str})
    u = d[d.usable].copy()
    u["dil_eff"] = u.dilution.fillna(1.0)
    return u


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
    rows = []
    for label, src, region, col, ls in SERIES:
        u = usable(src)
        # thresholds of the run in each period range (1-40 d and 0.2-1 d)
        thr = {pre: float(np.percentile(u[f"{pre}inv_snr"], 99)) for pre in k.BLS_RANGES}
        scale = np.sqrt(np.array([thr["" if p >= k.BLS_RANGES[""][0] else "s"]
                                  for p in k.P_GRID]) / k.SNR_PERIODIC)
        g = u if region is None else u[u.region == region]
        # (a) R_min(P): analytic S/N 9 values of per_lc.csv scaled to the threshold
        pcols = [f"rp_{p}" for p in k.P_GRID]
        g2 = g.copy()
        g2[pcols] = g2[pcols].fillna(np.inf)
        best = g2.loc[g2.groupby("twomass")[f"rp_{k.P_GRID[10]}"].idxmin()]
        rmed = np.median(best[pcols].to_numpy(), axis=0) * scale
        n = best.twomass.nunique()
        # the two period ranges have separate thresholds: no line across 1 d
        lo = k.P_GRID < k.BLS_RANGES[""][0]
        ax[0].plot(k.P_GRID[~lo], rmed[~lo], color=col, ls=ls, lw=2, label=f"{label} ({n})")
        ax[0].plot(k.P_GRID[lo], rmed[lo], color=col, ls=ls, lw=2)
        # (b) limit vs radius with the calibrated recovery of this source
        cal = pd.read_csv((RES / "everest" if src == "everest" else RES)
                          / "injection_calibration.csv")
        ne = ki.neff(g, ki.calibrated_recovery(cal), list(RADII)).groupby("R").w.mean()
        lim = 2.3 / ne.to_numpy()
        ax[1].plot(ne.index, np.where(lim <= 1, lim, np.nan), color=col, ls=ls, lw=2,
                   label=label)
        rows += [dict(series=label, R=R, neff=v, limit90=2.3 / v if v > 0 else np.inf)
                 for R, v in ne.items()]
    for R, name in [(1, "Earth"), (3.9, "Neptune"), (11.2, "Jupiter")]:
        ax[0].axhline(R, color="0.6", lw=0.6, zorder=0)
        ax[0].text(0.31, R * 1.06, name, fontsize=7, color="0.4")
    ax[0].axvline(k.BLS_RANGES[""][0], color="0.85", lw=0.8, zorder=0)
    ax[0].set(xscale="log", yscale="log", xlim=(0.3, 20), ylim=(0.8, 40),
              xlabel="orbital period (d)", ylabel="smallest detectable radius (R$_\\oplus$)")
    ax[0].set_xticks([0.3, 1, 3, 10, 20])
    ax[0].set_xticklabels(["0.3", "1", "3", "10", "20"])
    ax[0].set_yticks([1, 2, 4, 10, 20, 40])
    ax[0].set_yticklabels(["1", "2", "4", "10", "20", "40"])
    ax[0].minorticks_off()
    ax[0].set_title("(a) median sensitivity", fontsize=9, loc="left")
    ax[0].legend(fontsize=7, frameon=False, loc="lower right")
    ax[1].axvline(11.2, color="0.6", lw=0.6, zorder=0)
    ax[1].text(11.6, 0.93, "Jupiter", fontsize=7, color="0.4", va="top")
    ax[1].set(xscale="log", xlim=(1.5, 16), ylim=(0, 1),
              xlabel="planet radius (R$_\\oplus$)",
              ylabel="90% upper limit on the fraction")
    ax[1].set_xticks([2, 3, 4, 6, 10, 15])
    ax[1].set_xticklabels(["2", "3", "4", "6", "10", "15"])
    ax[1].set_title("(b) no detection, P = 1-20 d", fontsize=9, loc="left")
    ax[1].grid(axis="y", color="0.9", lw=0.6)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig_limits.{ext}", dpi=200)
    pd.DataFrame(rows).to_csv(OUT / "limits_vs_radius.csv", index=False)
    t = pd.DataFrame(rows)
    for s, g in t.groupby("series"):
        x = g[g.limit90 < 1]
        print(f"{s}: limit < 1 from R = {x.R.min():.1f} R_E; at 11.2: "
              f"{np.interp(11.2, g.R, g.limit90):.3f}")
    print(f"written {OUT / 'fig_limits.png'}")


if __name__ == "__main__":
    main()
