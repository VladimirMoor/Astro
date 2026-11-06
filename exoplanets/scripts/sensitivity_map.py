"""Sensitivity map and occurrence upper limit from the injection-recovery trials (scripts/inject_chains.py).

    .venv/bin/python scripts/sensitivity_map.py nokoi_quiet
    .venv/bin/python scripts/sensitivity_map.py --combine nokoi_quiet nokoi_quiet2     # joint limit

Recovery fraction in bins of planet radius and period, and as a function of the TTV amplitude.
Upper limit: with no planet found among the N stars of the sample, the share of stars hosting a
planet of a bin is below 2.30 / (N <p_tr> eps) at 90% confidence (Poisson, zero events), where eps
is the recovery fraction of the bin and <p_tr> = <R*/a> the transit probability averaged over the
stars of the sample at the bin's period (DR25 radius and log g, circular orbits). The expected S/N
of one transit is depth / CDPP_6h * sqrt(duration / 6 h) with the DR25 CDPP, as in the Kepler
papers. The CDPP of a few "quiet" stars is far too low (KIC 7940959: 31 ppm in the catalogue, the
flux scatters 50 times more): the robust scatter of the flattened flux in 6-h bins is measured for
every star (star_noise.csv, typically 0.5 of the CDPP, as a MAD is below an rms) and stars where it
exceeds twice the CDPP are left out of the S/N curves (not out of the map or the limits). Writes
results/single_events/injection_<name>/{sensitivity.csv, upper_limits.csv, sensitivity.png}.
"""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
P_BINS = [20, 50, 100, 200, 500]
R_BINS = [1, 2, 3, 4, 6, 10, 20]
A_BINS = [0, 0.02, 0.1, 0.3, 1.0, 2.0]


def noise_6h(kic):
    """Robust scatter (1.4826 MAD) of the flattened flux averaged in 6-h bins, ppm."""
    from ttv.lightcurve import flatten, load_kepler
    lc = load_kepler(int(kic))
    r = flatten(lc["time"], lc["flux"], window_days=1.0) - 1      # flatten returns the detrended flux
    b = pd.Series(r).groupby(np.floor(lc["time"] / 0.25)).agg(["mean", "size"])
    m = b["mean"][b["size"] >= 8].values
    return 1.4826e6 * np.median(np.abs(m - np.median(m)))


def star_noise(kics, path):
    old = pd.read_csv(path) if path.exists() else pd.DataFrame(columns=["kic", "noise6h_ppm"])
    todo = sorted(set(kics) - set(old.kic))
    if todo:
        print(f"measuring the noise of {len(todo)} stars", flush=True)
        with ProcessPoolExecutor(4) as pool:
            new = pd.DataFrame({"kic": todo, "noise6h_ppm": list(pool.map(noise_6h, todo, chunksize=20))})
        old = pd.concat([old, new], ignore_index=True) if len(old) else new
        old.to_csv(path, index=False, float_format="%.2f")
    return old


def transit_probability(stars, period):
    mass = 10 ** (stars.logg - 4.438) * stars.radius ** 2
    a_rs = 215.03 * mass ** (1 / 3) * (period / 365.25) ** (2 / 3) / stars.radius
    return float(np.mean(1 / a_rs))


def main(name):
    out = ROOT / "results" / "single_events" / f"injection_{name}"
    d = pd.read_csv(out / "trials.csv")
    d = d[d.error.isna() | (d.error == "")]
    d["recovered"] = d.chain & (d.n_ok_star - d.chain_n_injected <= 40) & (d.n_junk_star <= 40)
    stars = pd.read_csv(ROOT / "samples" / f"{name}.csv").drop_duplicates("kic")
    d = d.merge(stars[["kic", "cdpp6h_ppm"]], on="kic", how="left")
    d = d.merge(star_noise(d.kic.unique(), out / "star_noise.csv"), on="kic", how="left")
    d["snr_transit"] = d.depth_ppm / d.cdpp6h_ppm * np.sqrt(d.duration_h / 6)     # expected S/N of one transit
    d["bad_cdpp"] = d.noise6h_ppm > 2 * d.cdpp6h_ppm
    u = d.drop_duplicates("kic")
    print(f"measured 6-h noise / DR25 CDPP: median {(u.noise6h_ppm / u.cdpp6h_ppm).median():.2f}; "
          f"> 2 for {u.bad_cdpp.sum()} of {len(u)} stars ({d.bad_cdpp.sum()} trials, left out of the S/N curves)")
    d["p_bin"] = pd.cut(d.period, P_BINS)
    d["r_bin"] = pd.cut(d.rp_earth, R_BINS)
    d["a_bin"] = pd.cut(d.ttv_amp_d, A_BINS, include_lowest=True)
    d["at_least_3"] = d.n_covered >= 3
    print(f"{len(d)} trials, recovered {d.recovered.mean():.1%}; with >= 3 covered transits {d.at_least_3.mean():.1%}")

    grid = d.groupby(["r_bin", "p_bin"], observed=False).agg(n=("recovered", "size"), eps=("recovered", "mean"))
    print("\nRecovery fraction, rows Rp [R_earth], columns P [d] (all TTV amplitudes):")
    print(grid.eps.unstack().round(2).to_string())
    print("\nTrials per cell:")
    print(grid.n.unstack().to_string())

    strong = d[(d.snr_transit > 12) & ~d.bad_cdpp]
    by_a = strong.groupby("a_bin", observed=False).agg(n=("recovered", "size"), eps=("recovered", "mean"))
    print("\nTransits with expected S/N > 12 each: recovery vs TTV amplitude [d]:")
    print(by_a.round(2).to_string())
    by_rel = strong.assign(rel=pd.cut(strong.ttv_amp_d / strong.period, [-1e-9, 0.002, 0.01, 0.02, 0.05, 0.1, 1]))
    print("\n... vs amplitude / period:")
    print(by_rel.groupby("rel", observed=False).recovered.agg(["size", "mean"]).round(2).to_string())
    by_snr = d[d.at_least_3 & ~d.bad_cdpp].assign(s=pd.cut(d.snr_transit, [0, 4, 6, 8, 10, 12, 16, 25, 1e9]))
    print("\nWith >= 3 covered transits: recovery vs expected S/N per transit:")
    print(by_snr.groupby("s", observed=False).recovered.agg(["size", "mean"]).round(2).to_string())

    rows = []
    for (rb, pb), g in d.groupby(["r_bin", "p_bin"], observed=True):
        for label, sel in (("all", g), ("A >= 0.3 d", g[g.ttv_amp_d >= 0.3])):
            if len(sel) < 10:
                continue
            eps = sel.recovered.mean()
            ptr = transit_probability(stars, np.sqrt(pb.left * pb.right))
            lim = 2.303 / (len(stars) * ptr * eps) if eps > 0 else np.inf
            rows.append({"rp_bin": str(rb), "p_bin": str(pb), "ttv": label, "n_trials": len(sel), "eps": eps,
                         "p_transit": ptr, "eta_90": lim})
    lim = pd.DataFrame(rows)
    print("\n90% upper limit on the share of stars with such a planet (no detection among", len(stars), "stars):")
    print(lim.round(3).to_string(index=False))
    # wide ranges, planets log-uniform in P and Rp as drawn: <p_tr eps> averaged trial by trial
    d["p_tr"] = [transit_probability(stars, p) for p in d.period]
    wide = []
    for (r0, r1), (p0, p1) in (((2, 3), (20, 200)), ((3, 10), (20, 200)), ((3, 10), (200, 500)), ((2, 10), (20, 500))):
        for label, amin in (("all", 0.0), ("A >= 0.3 d", 0.3)):
            sel = d[d.rp_earth.between(r0, r1) & d.period.between(p0, p1) & (d.ttv_amp_d >= amin)]
            pe = float(np.mean(sel.p_tr * sel.recovered))
            wide.append({"rp": f"{r0}-{r1}", "period": f"{p0}-{p1}", "ttv": label, "n_trials": len(sel),
                         "eps": sel.recovered.mean(), "p_transit_eps": pe, "n_stars": len(stars),
                         "eta_90": 2.303 / (len(stars) * pe)})
    wide = pd.DataFrame(wide)
    print("\nWide ranges (log-uniform in P and Rp):")
    print(wide.round(4).to_string(index=False))
    wide.to_csv(out / "upper_limits_wide.csv", index=False, float_format="%.4g")
    grid.reset_index().astype({"r_bin": str, "p_bin": str}).to_csv(out / "sensitivity.csv", index=False, float_format="%.3f")
    lim.to_csv(out / "upper_limits.csv", index=False, float_format="%.4g")
    plot(d, grid, by_a, out)


def plot(d, grid, by_a, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    eps = grid.eps.unstack().values.astype(float)
    n = grid.n.unstack().values
    eps[n < 10] = np.nan                       # too few trials to quote
    im = ax[0].imshow(eps, origin="lower", cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax[0].set_xticks(range(len(P_BINS) - 1), [f"{a}-{b}" for a, b in zip(P_BINS[:-1], P_BINS[1:])])
    ax[0].set_yticks(range(len(R_BINS) - 1), [f"{a}-{b}" for a, b in zip(R_BINS[:-1], R_BINS[1:])])
    for (i, j), v in np.ndenumerate(eps):
        txt = f"{v:.2f}" if np.isfinite(v) else f"n={n[i, j]}"
        ax[0].text(j, i, txt, ha="center", va="center", color="w" if not v >= 0.6 else "k", fontsize=8)
    ax[0].set_xlabel("period [d]")
    ax[0].set_ylabel("planet radius [R_earth]")
    ax[0].set_title("recovered share (all TTV amplitudes, 4000 trials)")
    fig.colorbar(im, ax=ax[0])
    s = d[(d.n_covered >= 3) & ~d.bad_cdpp]
    x = np.clip(s.snr_transit, 1, 100)
    bins = np.logspace(0, 2, 16)
    k = np.digitize(x, bins)
    c = [(bins[i - 1] * bins[i]) ** 0.5 for i in range(1, len(bins)) if np.sum(k == i) >= 5]
    f = [s.recovered[k == i].mean() for i in range(1, len(bins)) if np.sum(k == i) >= 5]
    ax[1].semilogx(c, f, "o-")
    ax[1].set_xlabel("expected S/N of one transit")
    ax[1].set_ylabel("recovered share")
    ax[1].set_title(">= 3 transits in the data (S/N from DR25 CDPP)")
    ax[1].grid(alpha=0.3)
    labels = [str(i) for i in by_a.index]
    ax[2].bar(range(len(by_a)), by_a.eps.values)
    ax[2].set_xticks(range(len(by_a)), labels, fontsize=7)
    ax[2].set_xlabel("TTV amplitude [d]")
    ax[2].set_ylabel("recovered share")
    ax[2].set_title("transits with S/N > 12 each")
    fig.tight_layout()
    fig.savefig(out / "sensitivity.png", dpi=90)


def combine(names):
    """Joint limit of several samples with no detection: 2.30 / sum over samples of N <p_tr eps>."""
    w = [pd.read_csv(ROOT / "results" / "single_events" / f"injection_{n}" / "upper_limits_wide.csv").assign(sample=n)
         for n in names]
    w = pd.concat(w)
    w["expected"] = w.n_stars * w.p_transit_eps          # planets expected to be found if every star had one
    j = w.groupby(["rp", "period", "ttv"], sort=False).agg(n_stars=("n_stars", "sum"), expected=("expected", "sum"))
    j["eta_90"] = 2.303 / j.expected
    print(j.round(4).to_string())
    out = ROOT / "results" / "single_events" / ("upper_limits_" + "+".join(names) + ".csv")
    j.reset_index().to_csv(out, index=False, float_format="%.4g")


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    if sys.argv[1] == "--combine":
        combine(sys.argv[2:])
    else:
        main(sys.argv[1])
