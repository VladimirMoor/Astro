"""Selection efficiency of the DR4 quality cuts, measured on a reference set of
real nearby stars: the Gaia Catalogue of Nearby Stars (GCNS, Gaia Collaboration,
Smart et al. 2021; external.gaiaedr3_gcns_main_1 in the Gaia archive).

Reference set: GCNS sources with dist_50 < 95 pc and EDR3 M_G > 14.3 (so that the DR4
counterpart is not lost to the M_G > 14 / parallax > 10 limits of our local faint sample
by measurement scatter alone). Each is linked to DR4 through gaiadr4.dr3_neighbourhood
(archive query) and its DR4 quality columns are taken from the local faint sample
data/gaia_dr4_100pc_faint.fits (script 01: parallax > 10, parallax_over_error > 5,
M_G > 14). A source absent from that file failed parallax_over_error > 5 and so fails our
cuts anyway. It counts as "selected" if it passes every cut used in the search:
  parallax_over_error > 10, BP and RP flux_over_error > 10,
  astrometric_excess_noise < 1, blended = 0,
  unreliable_astrometry = false, unreliable_g_photometry = false.
Efficiency eta(G, BP-RP) is tabulated on the GCNS (EDR3) G and colour. The reference
set spans G ~ 14-21; for G < 14 (only reached by models with M_G < 9 inside 100 pc) the
value of the brightest populated bin is used.

What this does NOT include: the detection completeness of EDR3/GCNS itself
(sources that Gaia never detected or GCNS rejected). It is the efficiency of our
cuts for a real, isolated source that Gaia did see.

Outputs: data/gcns_dr4_quality.fits (per source), data/completeness_dr4.fits
         (eta grid), figures/completeness_dr4.png
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor

import matplotlib
import numpy as np
import pyvo
from astropy.table import Table, vstack

matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
SID_MAX = 12 * 4**12 * 2**35
NCHUNK = 64
Q = """
SELECT g.source_id AS dr3_id, g.phot_g_mean_mag AS g3,
       g.phot_bp_mean_mag - g.phot_rp_mean_mag AS br3, g.parallax AS plx3,
       g.dist_50, g.gcns_prob, g.wd_prob,
       n.source_id AS dr4_id, n.angular_distance, n.magnitude_difference
FROM external.gaiaedr3_gcns_main_1 AS g
LEFT OUTER JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id = g.source_id
WHERE g.dist_50 < 95 AND g.phot_g_mean_mag + 5 * LOG10(g.parallax) - 10 > 14.3
"""
GB = np.arange(4.0, 21.01, 0.25)
CB = np.array([-0.6, 0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.5])


def run(q, tries=6):
    err = None
    for k in range(tries):
        try:
            job = TAP.submit_job(q, maxrec=2_000_000)
            job.run()
            while job.phase in ("PENDING", "QUEUED", "EXECUTING"):
                time.sleep(3)
            if job.phase == "COMPLETED":
                return job.fetch_result().to_table()
            err = job.phase
        except Exception as e:
            err = repr(e)
        time.sleep(5 * (k + 1))
    raise RuntimeError(err)


def run_range(a, b, depth=0):
    try:
        return run(Q + f" AND g.source_id >= {a} AND g.source_id < {b}", tries=3)
    except RuntimeError:
        if depth > 3:
            raise
        step = (b - a) // 4
        return vstack([run_range(a + i * step, b if i == 3 else a + (i + 1) * step, depth + 1)
                       for i in range(4)])


def fetch():
    """Chunked archive query; each chunk is cached in data/chunks/ so a dropped
    connection only costs that chunk."""
    out = "data/gcns_dr4_quality.fits"
    if os.path.exists(out):
        return Table.read(out)
    os.makedirs("data/chunks", exist_ok=True)
    edges = np.linspace(0, SID_MAX, NCHUNK + 1).astype(np.int64)

    def one(i):
        fn = f"data/chunks/gcns_{i:03d}.fits"
        if os.path.exists(fn):
            return Table.read(fn)
        r = run_range(int(edges[i]), int(edges[i + 1]))
        r.write(fn, overwrite=True)
        print(f"  chunk {i + 1}/{NCHUNK}: {len(r)} rows", flush=True)
        return r

    with ThreadPoolExecutor(3) as ex:
        parts = list(ex.map(one, range(NCHUNK)))
    t = vstack([p for p in parts if len(p)])
    t = attach_dr4(best_match(t))
    t.write(out, overwrite=True)
    return t


def attach_dr4(t):
    """Add DR4 quality columns from the local faint sample; missing -> masked (fails cuts)."""
    from astropy.table import join
    f = Table.read("data/gaia_dr4_100pc_faint.fits")
    cols = ["source_id", "parallax", "parallax_over_error", "phot_g_mean_mag", "bp_rp",
            "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error",
            "astrometric_excess_noise", "blended", "unreliable_astrometry",
            "unreliable_g_photometry"]
    f = f[cols]
    f.rename_column("source_id", "dr4_id")
    t["dr4_id"] = np.asarray(t["dr4_id"].filled(0) if hasattr(t["dr4_id"], "filled")
                             else t["dr4_id"]).astype(np.int64)
    return join(t, f, keys="dr4_id", join_type="left")


def best_match(t):
    """One DR4 row per GCNS source: smallest angular distance among neighbours."""
    t = t[np.argsort(np.asarray(t["angular_distance"].filled(np.inf)
                                if hasattr(t["angular_distance"], "filled") else t["angular_distance"]))]
    _, idx = np.unique(np.asarray(t["dr3_id"]), return_index=True)
    return t[np.sort(idx)]


def passed(t):
    def a(c, fill):
        x = t[c]
        return np.asarray(x.filled(fill) if hasattr(x, "filled") else x)
    has = np.isfinite(np.asarray(a("parallax_over_error", np.nan), float))  # in local DR4 faint sample
    q = (has & (a("parallax_over_error", 0) > 10)
         & (a("phot_bp_mean_flux_over_error", 0) > 10)
         & (a("phot_rp_mean_flux_over_error", 0) > 10)
         & (a("astrometric_excess_noise", 99) < 1)
         & (a("blended", 1).astype(int) == 0)
         & (~a("unreliable_astrometry", True).astype(bool))
         & (~a("unreliable_g_photometry", True).astype(bool)))
    return q, has


def grid(t, sel):
    G = np.asarray(t["g3"].filled(np.nan) if hasattr(t["g3"], "filled") else t["g3"], float)
    C = np.asarray(t["br3"].filled(np.nan) if hasattr(t["br3"], "filled") else t["br3"], float)
    C = np.where(np.isfinite(C), C, 99)
    n_all = np.histogram2d(G, C, [GB, CB])[0]
    n_sel = np.histogram2d(G[sel], C[sel], [GB, CB])[0]
    n_all1 = np.histogram(G, GB)[0]
    n_sel1 = np.histogram(G[sel], GB)[0]
    eta1 = np.where(n_all1 >= 20, n_sel1 / np.maximum(n_all1, 1), np.nan)
    ok = np.where(np.isfinite(eta1))[0]
    eta1[:ok[0]] = eta1[ok[0]]      # brighter than the reference set: brightest populated bin
    eta1[ok[-1] + 1:] = 0.0         # fainter than the reference set: not selected
    eta = np.where(n_all >= 20, n_sel / np.maximum(n_all, 1), np.nan)
    # sparse cells: fall back to the colour-averaged value at that G
    eta = np.where(np.isfinite(eta), eta, eta1[:, None])
    return eta, n_all, eta1


def main():
    t = fetch()
    sel, has = passed(t)
    print(f"GCNS ref set: {len(t)}, DR4 counterpart in faint sample {has.sum()} "
          f"({has.mean():.4f}), passing all cuts {sel.sum()} ({sel.mean():.4f})")
    eta, n_all, eta1 = grid(t, sel)
    gc = 0.5 * (GB[1:] + GB[:-1])
    print("\nG     N      eta   (colour-averaged)")
    for g, n, e in zip(gc, np.histogram(np.asarray(t["g3"]), GB)[0], eta1):
        if g >= 15 and abs((g - 0.125) * 2 - round((g - 0.125) * 2)) < 1e-6:
            print(f"{g:5.2f} {n:6d} {e:.3f}")
    # cut-by-cut breakdown for the faint end
    G = np.asarray(t["g3"])
    for lo, hi in [(17, 18), (18, 19), (19, 19.5), (19.5, 20), (20, 20.5)]:
        m = (G >= lo) & (G < hi)
        tt = t[m]
        def frac(c, thr, op):
            x = tt[c]
            x = np.asarray(x.filled(np.nan) if hasattr(x, "filled") else x, float)
            return np.mean(op(x, thr))
        print(f"G {lo}-{hi}: N={m.sum()} has={has[m].mean():.3f} "
              f"poe>10 {frac('parallax_over_error', 10, np.greater):.3f} "
              f"bp>10 {frac('phot_bp_mean_flux_over_error', 10, np.greater):.3f} "
              f"rp>10 {frac('phot_rp_mean_flux_over_error', 10, np.greater):.3f} "
              f"aen<1 {frac('astrometric_excess_noise', 1, np.less):.3f} all {sel[m].mean():.3f}")

    out = Table()
    out["G_lo"] = np.repeat(GB[:-1], len(CB) - 1)
    out["BR_lo"] = np.tile(CB[:-1], len(GB) - 1)
    out["eta"] = eta.ravel()
    out["n"] = n_all.ravel().astype(int)
    out.meta["GBIN"] = 0.25
    out.write("data/completeness_dr4.fits", overwrite=True)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    im = ax[0].pcolormesh(CB, GB, eta, vmin=0, vmax=1, cmap="viridis")
    ax[0].invert_yaxis()
    ax[0].set_xlabel("BP-RP (EDR3)")
    ax[0].set_ylabel("G (EDR3)")
    ax[0].set_ylim(21, 8)
    plt.colorbar(im, ax=ax[0], label="fraction passing DR4 cuts")
    ax[0].set_title("Selection efficiency on GCNS (<100 pc)")
    ax[1].plot(gc, eta1, "k-", label="all colours")
    for lo, hi, c in [(-0.6, 1.0, "tab:blue"), (1.0, 2.5, "tab:orange"), (2.5, 5.5, "tab:red")]:
        m = (np.asarray(t["br3"], float) >= lo) & (np.asarray(t["br3"], float) < hi)
        na = np.histogram(G[m], GB)[0]
        ns = np.histogram(G[m & sel], GB)[0]
        ax[1].plot(gc, np.where(na >= 20, ns / np.maximum(na, 1), np.nan), c, label=f"{lo} ≤ BP-RP < {hi}")
    ax[1].set_xlim(8, 21)
    ax[1].set_ylim(0, 1.02)
    ax[1].set_xlabel("G")
    ax[1].set_ylabel("efficiency")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("figures/completeness_dr4.png", dpi=120)
    print("saved figures/completeness_dr4.png")


if __name__ == "__main__":
    main()
