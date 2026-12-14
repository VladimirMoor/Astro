"""Pan-STARRS1 colours of the sub-WD objects as a test of the optically thin nugget hypothesis.

Part 1: PS1 (and AllWISE) photometry via the Gaia DR3 best-neighbour tables, cached in data/subwd_ps1.fits
(127 objects with DR3 ids; 2MASS is too shallow for G ~ 18-20.7 white dwarfs).
Part 2: synthetic PS1 AB colours (passbands: SVO, PAN-STARRS/PS1.grizy) of
  - blackbodies 2500-60000 K -> locus g-r, r-i, i-z as a function of Gaia BP-RP;
  - the optically thin nugget Cloudy spectra at rho_core = rho_sun (25 models, script 16); "visible" = M_G < 20.
Residuals d = colour - blackbody(BP-RP). White dwarfs with a spectral class (literature or our spectra) give the
empirical scatter of real WDs about the blackbody locus (Balmer lines etc.). For each object:
  chi2_WD  = sum_c (d_c - median_WD,c)^2 / (sigma_c^2 + s_WD,c^2)
  chi2_nug = min over visible nugget models with |BP-RP_model - BP-RP_obs| < 0.3 of
             sum_c (d_c - d_model,c)^2 / (sigma_c^2 + 0.03^2)
Nugget models are rejected for an object if chi2_nug > chi2_3dof(99.73%) = 14.2.
Output: data/subwd_ps1_test.csv, figures/subwd_ps1_colours.png
"""
import io
import os
import sys

import numpy as np
import requests
from astropy.io.votable import parse_single_table
from astropy.table import Table

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
OUT = "data/subwd_ps1.fits"


def tap(q):
    r = requests.post(URL, timeout=(20, 300),
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=q))
    r.raise_for_status()
    return parse_single_table(io.BytesIO(r.content)).to_table()


def fetch():
    lit = Table.read("data/subwd_literature.fits")
    col = "dr3_source_id" if "dr3_source_id" in lit.colnames else "source_id"
    ids = [int(x) for x in np.asarray(lit[col]) if int(x) > 0]
    idl = ",".join(map(str, ids))
    q = f"""SELECT x.source_id, x.original_ext_source_id AS ps1_id, x.angular_distance, x.number_of_neighbours,
       p.g_mean_psf_mag AS g, p.g_mean_psf_mag_error AS e_g, p.r_mean_psf_mag AS r, p.r_mean_psf_mag_error AS e_r,
       p.i_mean_psf_mag AS i, p.i_mean_psf_mag_error AS e_i, p.z_mean_psf_mag AS z, p.z_mean_psf_mag_error AS e_z,
       p.y_mean_psf_mag AS y, p.y_mean_psf_mag_error AS e_y, p.n_detections, p.obj_info_flag, p.quality_flag
FROM gaiadr3.panstarrs1_best_neighbour AS x
JOIN gaiadr2.panstarrs1_original_valid AS p ON p.obj_id = x.original_ext_source_id
WHERE x.source_id IN ({idl})"""
    T = tap(q)
    q2 = f"""SELECT x.source_id, a.w1mpro, a.w1mpro_error, a.w2mpro, a.w2mpro_error
FROM gaiadr3.allwise_best_neighbour AS x JOIN gaiadr1.allwise_original_valid AS a
  ON a.allwise_oid = x.allwise_oid WHERE x.source_id IN ({idl})"""
    W = tap(q2)
    q3 = f"""SELECT x.source_id, t.j_m, t.j_msigcom, t.h_m, t.h_msigcom, t.ks_m, t.ks_msigcom
FROM gaiadr3.tmass_psc_xsc_best_neighbour AS x
JOIN gaiadr3.tmass_psc_xsc_join AS j ON j.clean_tmass_psc_xsc_oid = x.clean_tmass_psc_xsc_oid
JOIN gaiadr1.tmass_original_valid AS t ON t.tmass_oid = j.original_psc_source_id
WHERE x.source_id IN ({idl})"""
    try:
        M = tap(q3)
    except Exception as e:  # 2MASS join is optional
        print("2MASS query failed:", str(e)[:200])
        M = Table()
    print(f"ids {len(ids)}: PS1 {len(T)}, AllWISE {len(W)}, 2MASS {len(M)}")
    from astropy.table import join
    out = Table(dict(source_id=np.array(ids, dtype=np.int64)))
    for X in (T, W, M):
        if len(X):
            if "SOURCE_ID" in X.colnames:
                X.rename_column("SOURCE_ID", "source_id")
            X["source_id"] = np.asarray(X["source_id"]).astype(np.int64)
            out = join(out, X, keys="source_id", join_type="left")
    out.write(OUT, overwrite=True)
    return out


C_LIGHT = 2.99792458e8
COLS = [("g", "r"), ("r", "i"), ("i", "z")]


def ps1_ab(lam_nm, Fl):
    out = {}
    for b in "grizy":
        d = np.loadtxt(f"data/ps1_passbands/PS1.{b}.dat")
        wl, Tr = d[:, 0] / 10, d[:, 1]
        f = np.interp(wl, lam_nm, Fl, left=0, right=0)
        out[b] = -2.5 * np.log10(np.trapezoid(f * Tr * wl, wl) / np.trapezoid(Tr * C_LIGHT * 1e9 / wl, wl))
    return out


def loci():
    sys.path.insert(0, "scripts")
    p16 = __import__("16_nugget_photometry")
    import pandas as pd
    bb = []
    for T in np.geomspace(2500, 60000, 120):
        lam = np.linspace(300, 1200, 3000)
        lm = lam * 1e-9
        F = 1 / lm**5 / np.expm1(6.62607e-34 * C_LIGHT / (lm * 1.380649e-23 * T))
        m = ps1_ab(lam, F)
        bb.append((p16.mags(lam, F * 1e30)[1], *[m[a] - m[b] for a, b in COLS]))
    bb = np.array(sorted(bb))
    pick = pd.read_csv("data/models/thin/nugget_photometry_check_1RhoDM.csv")
    nug = []
    for _, r in pick.iterrows():
        lam, Lt, Ll = p16.read_con(f"data/models/thin/con/{r['name']}")
        m = ps1_ab(lam, Lt)
        nug.append(dict(name=r["name"], MG=r.MG_mine, BR=r.BR_mine, ew=r.ew_Ha_NII_nm,
                        **{f"{a}{b}": m[a] - m[b] for a, b in COLS}))
    nug = pd.DataFrame(nug)
    return bb, nug


def bb_at(bb, br):
    return np.array([np.interp(br, bb[:, 0], bb[:, k + 1]) for k in range(len(COLS))]).T


def test():
    import csv
    import pandas as pd
    from astropy.table import join
    from scipy.stats import chi2
    T = Table.read(OUT)
    L = Table.read("data/subwd_literature.fits")
    L["source_id"] = np.asarray(L["dr3_source_id"]).astype(np.int64)
    L = L[L["source_id"] > 0]
    L.keep_columns(["source_id", "MG", "bp_rp", "sp_class", "sp_src", "otype"])
    J = join(L, T, keys="source_id", join_type="left").to_pandas()
    unc = {int(r["dr3_source_id"]) for r in csv.DictReader(open("data/subwd_no_classification.csv"))}
    J["unclassified"] = J.source_id.isin(unc)
    bb, nug = loci()
    nug["d"] = list(np.array([nug[f"{a}{b}"] for a, b in COLS]).T - bb_at(bb, nug.BR.values))
    vis = nug[nug.MG < 20].reset_index(drop=True)
    print("visible nugget models (rho_core = rho_sun):")
    for _, r in vis.iterrows():
        print(f"  M_G {r.MG:5.2f} BP-RP {r.BR:5.2f} EW(Ha) {r.ew:6.2f} nm  residual g-r/r-i/i-z "
              + " ".join(f"{x:+.2f}" for x in r.d))
    good = np.ones(len(J), bool)
    D, S = [], []
    for a, b in COLS:
        ma, mb = J[a].astype(float), J[b].astype(float)
        ea, eb = J[f"e_{a}"].astype(float), J[f"e_{b}"].astype(float)
        good &= np.isfinite(ma) & np.isfinite(mb) & (ma > 0) & (mb > 0) & (ea < 0.15) & (eb < 0.15)
        D.append(ma - mb)
        S.append(np.hypot(ea, eb))
    D = np.array(D).T - bb_at(bb, J.bp_rp.values.astype(float))
    S = np.array(S).T
    J["good"] = good
    cls = good & J.sp_class.notna() & (J.sp_class.astype(str).str.len() > 0) & ~J.unclassified
    med = np.nanmedian(D[cls], axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(D[cls] - med), axis=0)
    sint = np.sqrt(np.maximum(mad**2 - np.nanmedian(S[cls] ** 2, axis=0), 0.02**2))
    print(f"classified WDs with PS1: {cls.sum()}; median residual " + " ".join(f"{x:+.3f}" for x in med)
          + "; intrinsic scatter " + " ".join(f"{x:.3f}" for x in sint))
    thr = chi2.ppf(0.9973, 3)
    rows = []
    for k in np.where(good)[0]:
        d, s = D[k], S[k]
        c_wd = float(np.sum((d - med) ** 2 / (s**2 + sint**2)))
        cand = vis[np.abs(vis.BR - J.bp_rp.iloc[k]) < 0.3]
        c_n = min((float(np.sum((d - np.asarray(m)) ** 2 / (s**2 + 0.03**2))) for m in cand.d), default=np.nan)
        rows.append(dict(source_id=J.source_id.iloc[k], unclassified=J.unclassified.iloc[k],
                         sp_class=J.sp_class.iloc[k], G_MG=J.MG.iloc[k], bp_rp=J.bp_rp.iloc[k],
                         d_gr=d[0], d_ri=d[1], d_iz=d[2], e_gr=s[0], e_ri=s[1], e_iz=s[2],
                         chi2_wd=c_wd, chi2_nug=c_n, n_models=len(cand),
                         nug_rejected=bool(np.isfinite(c_n) and c_n > thr),
                         wd_ok=bool(c_wd < thr)))
    R = pd.DataFrame(rows)
    R.to_csv("data/subwd_ps1_test.csv", index=False)
    for lab, g in [("classified", R[~R.unclassified]), ("unclassified", R[R.unclassified])]:
        n = len(g)
        t = g[g.n_models > 0]
        print(f"{lab}: {n} with good PS1; with a nugget model at their colour {len(t)}; nugget rejected "
              f"{int(t.nug_rejected.sum())}; WD-consistent {int(g.wd_ok.sum())}; "
              f"neither (nugget not rejected and WD chi2 > thr) {int(((~t.nug_rejected) & (~t.wd_ok)).sum())}")
    return R, vis, bb, med, sint


def plot(R, vis, bb):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    labs = ["g-r", "r-i", "i-z"]
    for k, ax in enumerate(axes):
        for unc, c, l in [(False, "tab:blue", "classified WD"), (True, "tab:red", "unclassified")]:
            g = R[R.unclassified == unc]
            ax.errorbar(g.bp_rp, g[["d_gr", "d_ri", "d_iz"][k]], yerr=g[["e_gr", "e_ri", "e_iz"][k]],
                        fmt="o", ms=3, color=c, alpha=0.7, label=l)
        ax.scatter(vis.BR, [d[k] for d in vis.d], marker="*", s=120, color="k", label="thin nugget model (M_G<20)")
        ax.axhline(0, color="grey", ls=":")
        ax.set_xlabel("Gaia BP-RP")
        ax.set_ylabel(f"{labs[k]} (PS1) minus blackbody")
        ax.set_ylim(-0.8, 0.6)
    axes[0].legend(fontsize=8)
    plt.suptitle("Sub-WD objects: Pan-STARRS1 colour residuals from the blackbody locus vs thin nugget models")
    plt.tight_layout()
    plt.savefig("figures/subwd_ps1_colours.png", dpi=120)
    print("saved figures/subwd_ps1_colours.png")


if __name__ == "__main__":
    T = fetch() if not os.path.exists(OUT) else Table.read(OUT)
    R, vis, bb, med, sint = test()
    plot(R, vis, bb)
