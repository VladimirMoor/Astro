"""Red nugget models without the BP flux cut.

The BP flux_over_error > 10 cut (Howe+2022) removes almost all red sources
(BP-RP > 2.5) fainter than G ~ 18.5-19 (script 31). For red models we therefore
use an alternative selection and CMD:
  cuts   : parallax_over_error > 10, RP flux_over_error > 10, AEN < 1, blended = 0,
           unreliable_astrometry = false, unreliable_g_photometry = false (no BP cut)
  CMD    : M_G vs G-RP (both bands well measured for red sources)
  box    : |d(G-RP)| < DGR, |dM_G| < 0.5
The model G-RP comes from the same blackbody photometry as script 23.
Background: faint part (M_G >= 14) from the local DR4 faint sample, bright part
(M_G < 14, G-RP > GRP_MIN) aggregated in the Gaia archive. Selection efficiency
of the new cuts is re-measured on GCNS (data/gcns_dr4_quality.fits, script 31).

Applied, as decided beforehand, to the thick models with blackbody BP-RP > 2.5 (the
only red models; no thin model is that red). Both limits are reported.

Outputs: data/dr4_100pc_bright_hist_grp.fits, data/completeness_dr4_nobp.fits,
         data/red_limits.csv, figures/red_limits.png
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import matplotlib
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table, vstack
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
ph = __import__("16_nugget_photometry")
t23 = __import__("23_thick_photometry")
c31 = __import__("31_completeness")
import counts  # noqa: E402

DGR, DMG, B, GRP_MIN = 0.15, 0.5, 0.05, 0.6
SID_MAX = 12 * 4**12 * 2**35
OFF = 1000  # bin index offset so that negative indices encode cleanly


# ---------- model photometry: G, BP, RP of a blackbody photosphere ----------
def bb_g_rp(T, R_m):
    lm = t23.LAM * 1e-9
    x = np.minimum(t23.H * t23.C / (lm * t23.KB * T), 700)
    Bl = 2 * t23.H * t23.C**2 / lm**5 / np.expm1(x)
    Llam = 4 * np.pi * R_m**2 * np.pi * Bl * 1e-9
    f = Llam / (4 * np.pi * (10 * ph.PC) ** 2)
    out = {}
    for b, (wl, Tr) in ph.BANDS.items():
        fi = np.interp(wl, t23.LAM, f, left=0, right=0)
        N = ph.PA / (ph.H * ph.C) * np.trapezoid(fi * Tr * wl * 1e-9, wl)
        with np.errstate(divide="ignore"):
            out[b] = -2.5 * np.log10(N) + ph.ZP[b]
    return out["G"], out["G"] - out["Grp"]


# ---------- bright background histogram (archive) ----------
QB = """SELECT FLOOR((phot_g_mean_mag - phot_rp_mean_mag) / {B}) AS ic,
       FLOOR((phot_g_mean_mag + 5 * LOG10(parallax) - 10) / {B}) AS im, COUNT(*) AS n
FROM gaiadr4.gaia_source
WHERE source_id >= {lo} AND source_id < {hi}
  AND parallax > 10 AND parallax_over_error > 10
  AND phot_rp_mean_flux_over_error > 10 AND astrometric_excess_noise < 1
  AND blended = 0 AND unreliable_astrometry = 'false' AND unreliable_g_photometry = 'false'
  AND parallax * POWER(10, (phot_g_mean_mag - 24) / 5.0) <= 1
  AND phot_g_mean_mag - phot_rp_mean_mag > {GRP_MIN}
GROUP BY ic, im"""


def bright_hist(nchunk=64):
    out = "data/dr4_100pc_bright_hist_grp.fits"
    if os.path.exists(out):
        return Table.read(out)
    import io
    import requests
    from astropy.io.votable import parse_single_table
    os.makedirs("data/chunks", exist_ok=True)
    URL = "https://gea.esac.esa.int/tap-server/tap/sync"

    def run(lo, hi):
        r = requests.post(URL, timeout=(20, 150), data=dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
            QUERY=QB.format(B=B, lo=lo, hi=hi, GRP_MIN=GRP_MIN)))
        r.raise_for_status()
        if b"QUERY_STATUS" in r.content[:4000] and b"ERROR" in r.content[:4000]:
            raise RuntimeError(r.text[:300])
        return parse_single_table(io.BytesIO(r.content)).to_table()

    def chunk(i, depth=0, lo=None, hi=None):
        cache = f"data/chunks/bright_grp_{i:03d}.fits"
        if depth == 0 and os.path.exists(cache):
            print(f"  bright chunk {i + 1}/{nchunk} (cached)", flush=True)
            return Table.read(cache)
        lo = SID_MAX * i // nchunk if lo is None else lo
        hi = SID_MAX * (i + 1) // nchunk if hi is None else hi
        err = ""
        r = None
        for tr in range(3):
            try:
                r = run(lo, hi)
                break
            except Exception as e:
                err = str(e)
                time.sleep(5 * (tr + 1))
        if r is None:
            if depth >= 4:
                raise RuntimeError(f"chunk {i} failed: {err[:200]}")
            mid = (lo + hi) // 2
            r = vstack([chunk(i, depth + 1, lo, mid), chunk(i, depth + 1, mid, hi)])
        if depth == 0:
            for c in r.colnames:
                r[c] = np.asarray(r[c])
            r.write(cache, overwrite=True)
            print(f"  bright chunk {i + 1}/{nchunk}", flush=True)
        return r

    with ThreadPoolExecutor(3) as ex:
        parts = list(ex.map(chunk, range(nchunk)))
    T = vstack([p for p in parts if len(p)])
    ic = np.asarray(T["ic"]).astype(int) + OFF
    im = np.asarray(T["im"]).astype(int) + OFF
    key = ic * 10000 + im
    u, inv = np.unique(key, return_inverse=True)
    n = np.bincount(inv, weights=np.asarray(T["n"]))
    H = Table(dict(g_rp_lo=(u // 10000 - OFF) * B, MG_lo=(u % 10000 - OFF) * B, n=n.astype(int)))
    H.meta["BIN"] = B
    H.write(out, overwrite=True)
    print("bright G-RP histogram: bins", len(H), "sources", int(H["n"].sum()))
    return H


# ---------- faint background (local) ----------
def faint_sources():
    t = counts.sel.load("dr4")

    def a(c, fill):
        x = t[c]
        return np.asarray(x.filled(fill) if hasattr(x, "filled") else x)
    q = ((a("parallax_over_error", 0) > 10) & (a("phot_rp_mean_flux_over_error", 0) > 10)
         & (a("astrometric_excess_noise", 99) < 1) & (a("blended", 1).astype(int) == 0)
         & (~a("unreliable_astrometry", True).astype(bool))
         & (~a("unreliable_g_photometry", True).astype(bool)))
    MG = np.asarray(t["MG"])
    grp = a("phot_g_mean_mag", np.nan) - a("phot_rp_mean_mag", np.nan)
    D = 1000 / np.asarray(t["parallax"])
    k = q & (MG >= 14) & np.isfinite(grp)
    print(f"faint sample: {len(t)}, pass no-BP cuts and M_G>=14: {k.sum()} "
          f"(with BP cut: {int((counts._q & (MG >= 14)).sum())})")
    return MG[k], grp[k], D[k]


# ---------- efficiency of the no-BP cuts on GCNS ----------
def efficiency():
    t = Table.read("data/gcns_dr4_quality.fits")

    def a(c, fill):
        x = t[c]
        return np.asarray(x.filled(fill) if hasattr(x, "filled") else x)
    has = np.isfinite(np.asarray(a("parallax_over_error", np.nan), float))
    sel = (has & (a("parallax_over_error", 0) > 10) & (a("phot_rp_mean_flux_over_error", 0) > 10)
           & (a("astrometric_excess_noise", 99) < 1) & (a("blended", 1).astype(int) == 0)
           & (~a("unreliable_astrometry", True).astype(bool))
           & (~a("unreliable_g_photometry", True).astype(bool)))
    eta, n_all, eta1 = c31.grid(t, sel)
    G = np.asarray(t["g3"], float)
    C = np.asarray(t["br3"].filled(np.nan) if hasattr(t["br3"], "filled") else t["br3"], float)
    print("\nefficiency, BP-RP > 2.5 (no-BP cuts vs. full cuts):")
    sel_full, _ = c31.passed(t)
    for lo in np.arange(17.0, 20.6, 0.5):
        m = (G >= lo) & (G < lo + 0.5) & (C > 2.5)
        if m.sum() >= 20:
            print(f"  G {lo:4.1f}-{lo + 0.5:4.1f}: N {m.sum():5d}  no-BP {sel[m].mean():.3f}  "
                  f"with BP {sel_full[m].mean():.3f}")
    out = Table()
    out["G_lo"] = np.repeat(c31.GB[:-1], len(c31.CB) - 1)
    out["BR_lo"] = np.tile(c31.CB[:-1], len(c31.GB) - 1)
    out["eta"] = eta.ravel()
    out["n"] = n_all.ravel().astype(int)
    out.meta["GBIN"] = 0.25
    out.write("data/completeness_dr4_nobp.fits", overwrite=True)
    gl, bl = np.unique(np.asarray(out["G_lo"])), np.unique(np.asarray(out["BR_lo"]))
    return gl, bl, eta


def main():
    H = bright_hist()
    MGf, GRf, Df = faint_sources()
    HC = np.asarray(H["g_rp_lo"]) + B / 2
    HM = np.asarray(H["MG_lo"]) + B / 2
    HN = np.asarray(H["n"])
    b = HM < 14
    HC, HM, HN = HC[b], HM[b], HN[b]
    gl, bl, grid = efficiency()

    def eta(G, BR):
        i = np.clip(np.searchsorted(gl, G, side="right") - 1, 0, len(gl) - 1)
        j = np.clip(np.searchsorted(bl, BR, side="right") - 1, 0, len(bl) - 1)
        return grid[i, j]

    def f_red(MG, GR, BR, cl=0.95, n=400):
        dm = counts.dmax(MG)
        nobs = int(np.sum((np.abs(GRf - GR) < DGR) & (np.abs(MGf - MG) < DMG) & (Df < dm)))
        if MG - DMG < 14:
            nobs += int(HN[(np.abs(HC - GR) < DGR) & (np.abs(HM - MG) < DMG)].sum())
        d = (np.arange(n) + 0.5) / n * dm
        V = float(np.sum(4 * np.pi * d**2 * eta(MG + 5 * np.log10(d / 10), np.full_like(d, BR))) * dm / n)
        if V <= 0:
            return np.inf, nobs
        return 0.5 * chi2.ppf(cl, 2 * (nobs + 1)) / V * counts.M_MS / counts.RHO_DM, nobs

    th = pd.read_csv("data/models/thick/thick_photometry.csv")
    R = pd.read_csv("data/mass_eps_limits.csv")
    rk = R[R.kind == "thick"].reset_index(drop=True)
    assert len(rk) == len(th)
    red = th.BR_bb > 2.5
    rows = []
    for i in np.where(red)[0]:
        r = th.iloc[i]
        G, GR = bb_g_rp(r["T"], r.R_m)
        f_new, n_new = f_red(r.MG_bb, GR, r.BR_bb) if np.isfinite(G) else (np.inf, 0)
        rows.append(dict(rho_core=r.rho_core, logxi=np.log10(r.xi), eps=np.sqrt(r.xi / 0.45),
                         logM=r.logM_g, T=r["T"], MG=r.MG_bb, BR=r.BR_bb, G_RP=GR,
                         f_bp=rk.f_max[i], n_bp=rk.n_obs[i], f_nobp=f_new, n_nobp=n_new))
    D = pd.DataFrame(rows)
    D.to_csv("data/red_limits.csv", index=False)

    vis = D[D.MG < 19.5]
    print(f"\nred thick models: {len(D)}; visible (M_G < 19.5): {len(vis)}")
    r = (vis.f_nobp / vis.f_bp)
    print(f"f(no BP)/f(BP cut): median {r.median():.3f}, 16-84% {r.quantile(.16):.3f}-{r.quantile(.84):.3f}")
    for lab, col in [("BP cut", "f_bp"), ("no BP", "f_nobp")]:
        print(f"  {lab:7s}: f<1 {np.mean(vis[col] < 1):.2f}, f<1% {np.mean(vis[col] < 0.01):.2f}, "
              f"f<0.1% {np.mean(vis[col] < 1e-3):.2f}, best {vis[col].min():.1e}")
    for rho, g in vis.groupby("rho_core"):
        for lab, col in [("BP cut", "f_bp"), ("no BP", "f_nobp")]:
            c1, c2 = g[g[col] < 1], g[g[col] < 0.01]
            s = f"f<1 eps {c1.eps.min():.0e}-{c1.eps.max():.0e}" if len(c1) else "f<1 nowhere"
            s += f"; f<1% eps {c2.eps.min():.0e}-{c2.eps.max():.0e}" if len(c2) else "; f<1% nowhere"
            print(f"  rho={rho:g} {lab:7s} (n={len(g)}): {s}; median f {g[col].median():.1e}")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    ax[0].loglog(vis.f_bp, vis.f_nobp, "o", ms=3)
    lim = [1e-5, 10]
    ax[0].plot(lim, lim, "k:")
    ax[0].set_xlabel("f_max, cuts with BP > 10 (BP-RP CMD)")
    ax[0].set_ylabel("f_max, no BP cut (G-RP CMD)")
    ax[0].set_title(f"red thick models (BP-RP > 2.5, M_G < 19.5), n = {len(vis)}")
    sc = ax[1].scatter(vis.G_RP, vis.MG, c=np.log10(vis.f_nobp), s=10, cmap="viridis_r", vmin=-4, vmax=0)
    ax[1].invert_yaxis()
    ax[1].set_xlabel("G - RP (model, blackbody)")
    ax[1].set_ylabel("M_G")
    plt.colorbar(sc, ax=ax[1], label="log10 f_max (no BP cut)")
    plt.tight_layout()
    plt.savefig("figures/red_limits.png", dpi=120)
    print("saved figures/red_limits.png")


if __name__ == "__main__":
    main()
