"""Figures for the Kepler-603 paper draft (results/kepler603/paper/).

    .venv/bin/python scripts/kepler603_figures.py [--tag _v2]

fig1_oc.pdf        O-C of b and c (Kepler) with the best stable N-body solution.
fig2_transits.pdf  b stacked at its measured times vs folded on a linear ephemeris, and c at its measured times.
fig3_grid.pdf      chi^2 of the 1840 grid fits against the period of the unseen planet, regular vs chaotic.
fig4_forecast.pdf  transits of c in 2026-2028: posterior of the N-body forecast vs the linear ephemeris
                   (needs mcmc_samples<tag>.csv from kepler603_mcmc.py analyse).
Colours: categorical slots 1-2 of the validated default palette (blue #257de0, orange #f47230); data in ink.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import kepler603_dynamics as dyn
from kepler603_solutions import long_times
from fit_ttv_transit import cutouts, fit_stack
from ttv.lightcurve import gap_edge_mask, load_kepler
from ttv.model import TransitTemplate

OUT = ROOT / "results" / "kepler603" / "paper"
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#1f1f1f", "#9c9c9c", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False,
                     "savefig.dpi": 300, "font.family": "DejaVu Sans"})
W1, W2 = 3.4, 7.1           # single and double column, inches


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def best_solution():
    s = pd.read_csv(dyn.OUT / "dynamics_solutions.csv")
    row = s[s.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
    return row, np.array(json.loads(row.p))


def fig1():
    row, p = best_solution()
    data, ephem = dyn.load_data()
    model = long_times(p, 1700.0)
    fig, axes = plt.subplots(2, 1, figsize=(W2, 4.0), sharex=True)
    for ax, name in zip(axes, ("b", "c")):
        tc, err = data[name]
        T0, P = ephem[name]
        n = np.round((tc - T0) / P)
        oc = (tc - T0 - n * P) * 24
        mt = model[name]
        mt = mt[(mt > tc.min() - P) & (mt < tc.max() + P)]
        nm = np.round((mt - T0) / P)
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.plot(mt, (mt - T0 - nm * P) * 24, "-", color=BLUE, lw=1.5, zorder=2,
                label=f"N-body: unseen planet at {row.PX:.2f} d, {row.mX_earth / 317.8:.2f} M$_J$ (M$_*$ = 1.1 M$_\\odot$)")
        ax.errorbar(tc, oc, yerr=err * 24, fmt="o", ms=2.8, color=INK, ecolor=MUTED, elinewidth=0.7, capsize=0,
                    zorder=3, label="Kepler transit times")
        ax.set_ylabel("O $-$ C [h]")
        ax.text(0.01, 0.05, f"Kepler-603 {name}  (P = {P:.2f} d)", transform=ax.transAxes, va="bottom", ha="left", fontsize=8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
    axes[1].set_xlabel("Time [BJD$_{\\rm TDB}$ $-$ 2454833]")
    fig.align_ylabels(axes)
    save(fig, "fig1_oc")


def stacks():
    data, ephem = dyn.load_data()
    lc = load_kepler(6786037)
    time, flux = np.asarray(lc["time"], float), np.asarray(lc["flux"], float)
    keep = ~gap_edge_mask(time) & np.isfinite(flux)
    out = {}
    for name, koi, other in (("b", "K00564.01", "K00564.02"), ("c", "K00564.02", "K00564.01")):
        k = keep.copy()
        mt = pd.read_csv(dyn.OUT / other / "transit_times.csv")
        ms = json.loads((dyn.OUT / other / "summary.json").read_text())
        for tcm in mt.tc[mt.flag.isin(["ok", "step", "shared", "weak"])].dropna():
            k &= np.abs(time - tcm) > 0.75 * ms["template"]["duration_hours"] / 24 + 0.05
        s = json.loads((dyn.OUT / koi / "summary.json").read_text())
        tp = s["template"]
        init = TransitTemplate(s["period"], tp["rp"], tp["a"], tp["b"])
        t = pd.read_csv(dyn.OUT / koi / "transit_times.csv")
        tcs = t.tc[t.flag == "ok"].values
        dts, fs = cutouts(time[k], flux[k], tcs, init.duration)
        best = fit_stack(dts, fs, init)
        out[name] = [(dts, fs, best, f"{name}, stacked at measured times ({len(dts)})")]
        if name == "b":
            T0, P = 171.92457, 21.05349939          # Kepler DR25 KOI table ephemeris of K00564.01
            n = np.arange(np.ceil((time.min() - T0) / P), np.floor((time.max() - T0) / P) + 1)
            cd, cf = cutouts(time[k], flux[k], T0 + n * P, init.duration)
            out[name].append((cd, cf, fit_stack(cd, cf, best), f"b, folded on the DR25 ephemeris ({len(cd)})"))
    return out


def fig2():
    st = stacks()
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.5), gridspec_kw={"width_ratios": [1, 1, 1.15]})
    panels = [("b", *st["b"][0], axes[0]), ("b", *st["b"][1], axes[1]), ("c", *st["c"][0], axes[2])]
    for name, dts, fs, tm, title, ax in panels:
        half = 0.9 if name == "b" else 0.9
        x, y = np.concatenate(dts), np.concatenate(fs)
        ax.plot(x * 24, (y - 1) * 1e6, ".", ms=0.8, color=GRID, zorder=1, rasterized=True)
        bins = np.arange(-half, half + 1e-9, 0.5 / 24)
        idx = np.digitize(x, bins)
        yb = [np.median(y[idx == j]) if np.sum(idx == j) > 5 else np.nan for j in range(1, len(bins))]
        eb = [1.253 * np.std(y[idx == j]) / np.sqrt(np.sum(idx == j)) if np.sum(idx == j) > 5 else np.nan
              for j in range(1, len(bins))]
        ax.errorbar((bins[:-1] + 0.25 / 24) * 24, (np.array(yb) - 1) * 1e6, yerr=np.array(eb) * 1e6, fmt="o",
                    ms=2.6, color=INK, ecolor=MUTED, elinewidth=0.6, capsize=0, zorder=3)
        g = np.linspace(-half, half, 800)
        ax.plot(g * 24, (tm(g) - 1) * 1e6, color=BLUE if "measured" in title else ORANGE, lw=1.4, zorder=2)
        ax.set_title(title, loc="left", fontsize=7.5)
        ax.text(0.03, 0.05, f"depth {tm.depth * 1e6:.0f} ppm, {tm.duration * 24:.1f} h", transform=ax.transAxes,
                fontsize=7)
        ax.set_xlabel("Hours from mid-transit")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    lim_b = (-1400, 600)
    axes[0].set_ylim(*lim_b); axes[1].set_ylim(*lim_b); axes[1].set_yticklabels([])
    axes[2].set_ylim(-5500, 1500)
    axes[0].set_ylabel("Flux $-$ 1 [ppm]")
    fig.tight_layout(w_pad=1.0)
    save(fig, "fig2_transits")


def fig3():
    g = [json.loads(l) for l in open(dyn.OUT / "dynamics_grid.jsonl")]
    PX = np.array([r["p"][10] for r in g]); chi2 = np.array([r["chi2"] for r in g])
    megno = np.array([r.get("megno", np.nan) for r in g], dtype=float)
    reg = np.isfinite(megno) & (megno < 2.2)
    fig, ax = plt.subplots(figsize=(W1, 2.5))
    Pb, Pc = 21.065, 127.907
    for x, lab in ((3 * Pb, "3:1 b / 2:1 c"), (1.5 * Pb, "3:2 b"), (2 * Pb, "2:1 b")):
        ax.axvline(x, color=GRID, lw=0.8, zorder=0)
        ax.text(x, 2.2e5, lab, ha="center", va="center", fontsize=6, color=MUTED,
                bbox=dict(fc="white", ec="none", pad=0.6))
    ax.axhline(86600, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.text(8.3, 86600 * 1.12, "b and c only", fontsize=6, color=MUTED, va="bottom")
    ax.scatter(PX[~reg], chi2[~reg], s=9, facecolors="none", edgecolors=MUTED, linewidths=0.5,
               label=f"chaotic or unstable ({(~reg).sum()})", zorder=1)
    ax.scatter(PX[reg], chi2[reg], s=12, color=BLUE, edgecolors="white", linewidths=0.4,
               label=f"regular, MEGNO < 2.2 ({reg.sum()})", zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(8, 115); ax.set_ylim(120, 3e5)
    ax.set_xticks([10, 20, 30, 50, 100]); ax.set_xticklabels(["10", "20", "30", "50", "100"])
    ax.set_xlabel("Period of the unseen planet [d]")
    ax.set_ylabel("$\\chi^2$ (65 transit times)")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6.5, handletextpad=0.2, columnspacing=1.0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    save(fig, "fig3_grid")


def fig4(tag):
    f = dyn.OUT / f"mcmc_samples{tag}.csv"
    if not f.exists():
        print("no", f.name, "- skip fig4"); return
    s = pd.read_csv(f)
    summ = json.loads((dyn.OUT / f"mcmc_summary{tag}.json").read_text())
    from astropy.time import Time
    today = Time.now().jd - 2454833.0
    fc = [e for e in summ["c_forecast"] if e["linear_bkjd"] > today]
    fig, ax = plt.subplots(figsize=(W1, 2.6))
    for i, e in enumerate(fc):
        lin = e["linear_bkjd"]
        for key, col, dy in (("all", INK, 0.12), ("stable", BLUE, -0.12)):
            q = np.array(e[key]) - lin          # 2.5, 16, 50, 84, 97.5 percentiles
            ax.plot([q[0], q[4]], [i + dy] * 2, color=col, lw=0.8)
            ax.plot([q[1], q[3]], [i + dy] * 2, color=col, lw=3.0, solid_capstyle="round")
            ax.plot(q[2], i + dy, "o", ms=3.5, color="white", mec=col, mew=1.0)
    ax.axvline(0, color=ORANGE, lw=1.2, zorder=0)
    ax.set_yticks(range(len(fc)))
    ax.set_yticklabels([Time(e["linear_bkjd"] + 2454833.0, format="jd").iso[:10] for e in fc])
    ax.set_ylim(len(fc) + 0.1, -0.5)
    ax.set_ylabel("Transit date (linear ephemeris)")
    ax.set_xlabel("Transit of c minus linear ephemeris [d]")
    ax.plot([], [], color=INK, lw=3, label="all posterior samples")
    ax.plot([], [], color=BLUE, lw=3, label="dynamically regular")
    ax.plot([], [], color=ORANGE, lw=1.2, label="linear ephemeris")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, fontsize=6, handlelength=1.4, columnspacing=0.8)
    if tag == "":
        ax.text(0.99, 0.02, "preliminary MCMC (wrong density prior)", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=6, color=MUTED)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    save(fig, f"fig4_forecast{tag}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="")
    ap.add_argument("--only", nargs="*", default=["1", "2", "3", "4"])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for k, fn in (("1", fig1), ("2", fig2), ("3", fig3)):
        if k in a.only:
            fn()
    if "4" in a.only:
        fig4(a.tag)
