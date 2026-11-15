"""Summary of the K2 young-brown-dwarf run (scripts/k2_young_bd.py): candidates after the
common-mode veto, sensitivity, the number of brown dwarfs effectively searched, and the expected
yield.

    .venv/bin/python scripts/k2_young_bd_summary.py [--out results/k2_young_bd] [--source everest]

1. Events: in every usable light curve, local maxima of the box-depth series (1 h and 2 h)
   above 6 sigma_box. Per campaign, 0.25-d bins holding events of >= 4 light curves are
   common-mode (spacecraft) times, as are the first 0.5 d of a campaign.
2. Threshold: in each period range of the search (1-40 d and 0.2-1 d) the detection S/N is the
   99th percentile of the BLS S/N of the inverted light curves (bumps instead of dips), so that
   roughly 1-2 of the ~160 light curves pass by noise alone. The nominal S/N 9 (stage-7 50 %
   point) is kept as the optimistic case.
3. Candidates: BLS signals of any pass above the threshold of their range whose transits do not
   fall on common-mode times; each gets a plot
   (<out>/bls/<epic>_c<campaign>_<range>p<pass>.png, range "" or "s").
4. Sensitivity: R_min(P) from k2_young_bd.py (S/N 9) scaled by sqrt(threshold / 9), with the
   threshold of the range that holds P.
   N_eff(R, P) = sum over light curves of P_transit * [R_min < R] (one entry per object, the
   best campaign), the number of brown dwarfs in which a planet of R at P would be found.
   With no detection the 90 % upper limit on the fraction with such a planet is 2.3 / N_eff.
   Expected yield = eta * <N_eff> over log-uniform P in 1-20 d, with eta = 0.20 for 2-4 R_E
   (Sestovic & Demory 2020, field ultracool dwarfs, K2).
"""
import argparse
import sys
from types import SimpleNamespace
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import k2_young_bd as k  # noqa: E402

RADII = [1.0, 2.0, 4.0, 11.2]
SRC = "pdcsap"  # light-curve source, set from --source
ETA_SD20 = 0.20


def events(u):
    ev = []
    for r in u.itertuples():
        t, f, _, _ = k.load(r.epic, r.campaign, SRC)
        res, _, _ = k.clean(t, f)
        for n in [2, 4]:
            bd = k.box_depths(res, n)
            s = 1.4826 * np.nanmedian(np.abs(bd - np.nanmedian(bd)))
            x = np.nan_to_num(bd / s)
            for i in np.where((x > 6) & (x >= np.roll(x, 1)) & (x >= np.roll(x, -1)))[0]:
                ev.append((r.epic, r.campaign, t[i], x[i]))
    e = pd.DataFrame(ev, columns=["epic", "campaign", "t", "snr"])
    return e.drop_duplicates(["epic", "t"])


def common_mode(e, u):
    bad = {}
    for c, g in e.groupby("campaign"):
        t0 = g.t.min() - 1
        b = np.floor((g.t - t0) / 0.25).astype(int)
        nlc = g.assign(b=b).groupby("b").epic.nunique()
        bins = set(nlc[nlc >= 4].index)
        bad[c] = (t0, bins)
    starts = {c: g.bls_t0.min() for c, g in u.groupby("campaign")}  # placeholder
    return bad, starts


def on_common_mode(times, c, bad, campaign_start):
    if c not in bad:
        return np.zeros(len(times), bool)
    t0, bins = bad[c]
    b = np.floor((np.asarray(times) - t0) / 0.25).astype(int)
    near = np.array([any(abs(bb - x) <= 1 for x in bins) for bb in b], dtype=bool)
    return near | (np.asarray(times) < campaign_start + 0.5)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/k2_young_bd")
    ap.add_argument("--source", choices=k.SOURCES, default="pdcsap")
    args = ap.parse_args()
    global SRC
    SRC = args.source
    out = ROOT / args.out
    d = pd.read_csv(out / "per_lc.csv", dtype={"epic": str})
    u = d[d.usable].copy()
    rcols = [c for c in d.columns if c.startswith(("rp_", "rs_"))]
    u[rcols] = u[rcols].fillna(np.inf)  # failed recovery: not sensitive
    print(f"light curves: {len(d)}, usable {len(u)} ({u.twomass.nunique()} objects); "
          f"unusable: {len(d) - len(u)} (no flux of their own, scatter > 10 % or a different "
          f"star matched)")
    print(f"diluted by a brighter neighbour (< 0.5 of the aperture flux): "
          f"{(u.dilution < 0.5).sum()}")

    thrs = {}
    for pre, (lo, hi) in k.BLS_RANGES.items():
        b, i_ = u[f"{pre}bls_snr"], u[f"{pre}inv_snr"]
        thrs[pre] = float(np.percentile(i_, 99))
        print(f"BLS S/N at {lo:g}-{hi:g} d, dips: median {b.median():.1f}, 99% "
              f"{np.percentile(b, 99):.1f}; bumps (inverted): median {i_.median():.1f}, 99% "
              f"{thrs[pre]:.1f}, max {i_.max():.1f}")
    thr = thrs[""]

    e = events(u)
    e.to_csv(out / "events_6sigma.csv", index=False)
    bad, _ = common_mode(e, u)
    starts = {}
    for r in u.itertuples():
        t, _, _, _ = k.load(r.epic, r.campaign, SRC)
        starts[r.campaign] = min(starts.get(r.campaign, np.inf), t[0])
    for c, (t0, bins) in bad.items():
        print(f"  campaign {c}: common-mode times {sorted(round(t0 + 0.25 * b, 2) for b in bins)}")

    # candidates
    cand = []
    npass = max(int(c[3:].split("_")[0]) for c in u.columns
                if c.startswith("bls") and c[3:4].isdigit())
    for r, pre, i in ((r, pre, i) for r in u.itertuples() for pre in k.BLS_RANGES
                      for i in range(1, npass + 1)):
        g = {key: getattr(r, f"{pre}bls{i}_{key}", np.nan)
             for key in ("p", "t0", "dur_h", "depth", "ntr", "snr")}
        if not g["snr"] > thrs[pre]:
            continue
        P, t0 = g["p"], g["t0"]
        t, f, _, _ = k.load(r.epic, r.campaign, SRC)
        res, _, _ = k.clean(t, f)
        m = np.isfinite(res)
        ep = np.unique(np.round((t[m][np.abs(((t[m] - t0 + P / 2) % P) - P / 2)
                                      < g["dur_h"] / 48] - t0) / P))
        times = t0 + ep * P
        cm = on_common_mode(times, r.campaign, bad, starts[r.campaign])
        cand.append(dict(epic=r.epic, campaign=r.campaign, bls_pass=f"{pre}{i}",
                         twomass=r.twomass,
                         region=r.region, spt=r.spt, P=P, t0=t0, depth=g["depth"],
                         dur_h=g["dur_h"], n_tr=g["ntr"], snr=g["snr"],
                         dilution=r.dilution, n_common_mode=int(cm.sum()),
                         times=" ".join(f"{x:.2f}" for x in times),
                         survives=bool((~cm).sum() >= 1 and cm.sum() == 0)))
        if cand[-1]["survives"]:
            row = SimpleNamespace(**{**r._asdict(), **{f"bls_{a}": b for a, b in g.items()}})
            k.plot_bls(t, f, res, row,
                       out / "bls" / f"{r.epic}_c{r.campaign}_{pre}p{i}.png")
    cand = pd.DataFrame(cand).sort_values("snr", ascending=False)
    cand.to_csv(out / "candidates.csv", index=False)
    pd.set_option("display.width", 220)
    print(f"\nBLS signals above S/N {thr:.1f} (1-40 d) or {thrs['s']:.1f} (0.2-1 d, pass "
          f"'s<i>'): {len(cand)}, not on common-mode times: "
          f"{cand.survives.sum()}")
    print(cand[["epic", "campaign", "bls_pass", "region", "spt", "P", "depth", "dur_h", "n_tr", "snr",
                "dilution", "n_common_mode", "survives"]].round(4).to_string(index=False))

    # sensitivity
    pcols = [c for c in d.columns if c.startswith("rp_")]
    P = np.array([float(c[3:]) for c in pcols])
    rows = []
    best = u.loc[u.groupby("twomass")[f"rp_{k.P_GRID[10]}"].idxmin()]  # best campaign per object
    for label, sc in [("nominal S/N 9", {pre: 1.0 for pre in thrs}),
                      (f"empirical S/N {thr:.1f}", {pre: np.sqrt(x / k.SNR_PERIODIC)
                                                    for pre, x in thrs.items()})]:
        for p, c in zip(P, pcols):
            rp = best[c].to_numpy() * sc["" if p >= k.BLS_RANGES[""][0] else "s"]
            ptr = best[f"ptr_{p}"].to_numpy()
            row = dict(case=label, P=p, rmin_q25=np.nanpercentile(rp, 25),
                       rmin_med=np.nanmedian(rp), rmin_q75=np.nanpercentile(rp, 75),
                       ptr_med=np.median(ptr))
            for R in RADII:
                row[f"neff_{R:g}"] = float(np.sum(ptr * (rp < R)))
                row[f"nsens_{R:g}"] = int(np.sum(rp < R))
            rows.append(row)
    sens = pd.DataFrame(rows)
    sens.to_csv(out / "sensitivity.csv", index=False)
    print(f"\nobjects (best campaign each): {len(best)}; host radius median "
          f"{best.r_sun.median():.2f} Rsun, mass median {best.m_sun.median() * 1047.6:.0f} M_Jup")
    print(sens[sens.P.isin([P[5], P[10], P[15]])].round(2).to_string(index=False))

    print("\nexpected yield and 90% upper limits (P log-uniform in 1-20 d):")
    for label, g in sens.groupby("case"):
        g = g[(g.P >= 1) & (g.P <= 20)]
        for R in RADII:
            ne = g[f"neff_{R:g}"].mean()
            line = f"  {label}: R < {R:g} R_E: <N_eff> = {ne:.1f}"
            if ne > 0:
                line += f", limit on the fraction (no detection) < {2.3 / ne:.2f}"
            print(line)
        ne3 = 0.5 * (g["neff_2"].mean() + g["neff_4"].mean())
        print(f"  {label}: eta = {ETA_SD20} for 2-4 R_E -> expected detections ~ "
              f"{ETA_SD20 * ne3:.2f} (between {ETA_SD20 * g['neff_2'].mean():.2f} and "
              f"{ETA_SD20 * g['neff_4'].mean():.2f})")

    # figure
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for label, g in sens.groupby("case"):
        ax[0].plot(g.P, g.rmin_med, label=f"median, {label}")
        ax[0].fill_between(g.P, g.rmin_q25, g.rmin_q75, alpha=0.2)
    for R, ls in zip([1, 2, 4], [":", "--", "-"]):
        ax[0].axhline(R, color="k", ls=ls, lw=0.6)
    ax[0].axhline(11.2, color="k", lw=0.6)
    ax[0].text(0.32, 11.8, "Jupiter", fontsize=8)
    ax[0].text(0.32, 4.2, "Neptune", fontsize=8)
    ax[0].text(0.32, 1.05, "Earth", fontsize=8)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("period (d)"); ax[0].set_ylabel("smallest detectable radius (R$_\\oplus$)")
    ax[0].set_title(f"K2, {len(best)} young brown dwarfs (quartiles shaded)", fontsize=10)
    ax[0].legend(fontsize=8)
    g = sens[sens.case == f"empirical S/N {thr:.1f}"]
    for R in RADII:
        ax[1].plot(g.P, g[f"neff_{R:g}"], label=f"R < {R:g} R$_\\oplus$")
    ax[1].set_xscale("log")
    ax[1].set_xlabel("period (d)")
    ax[1].set_ylabel("N$_{eff}$ = $\\Sigma$ P$_{transit}$ (detectable)")
    ax[1].set_title(f"brown dwarfs effectively searched (S/N {thr:.0f})", fontsize=10)
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "sensitivity.png", dpi=110)
    plt.close(fig)
    print(f"\nwritten {out / 'sensitivity.csv'}, {out / 'candidates.csv'}, {out / 'sensitivity.png'}")


if __name__ == "__main__":
    main()
