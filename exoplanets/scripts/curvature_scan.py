"""Curved O-C over Kepler + TESS: period change or light travel time around a hidden companion.

    .venv/bin/python scripts/curvature_scan.py tess_followup

For every KOI of a processed sample that was detected in TESS (results/<name>/tess_summary.csv,
scripts/tess_sample.py), the Kepler transit times ("ok", 5-sigma outliers clipped) and the
usable TESS season offsets are fitted with a line and a parabola in epoch. Kepler errors are
inflated by sqrt(chi2/dof) of the Kepler parabola; the TESS errors get the rms of the Kepler
O-C added in quadrature (TTVs continue), as in tess_sample.summarise. Columns:
- q_kep, q_kep_sig: quadratic coefficient [min / epoch^2] from Kepler alone and its significance;
- chi2_tess_vs_kepler_line / _quad: the TESS offsets against the extrapolated Kepler line and
  parabola; kepler_predicts: the parabola fits them (chi2 <= 4 per season) and the line does not
  (chi2 >= 25 per season), the Kepler-74 b test;
- q_all, q_all_sig, dbic: the same over Kepler + TESS, and BIC(line) - BIC(parabola);
- dpdt_ms_yr, accel_m_s_yr: the quadratic term as dP/dt and as a line-of-sight acceleration
  of the star if it were light travel time;
- ttv: the Kepler O-C scatters well beyond its errors around the parabola (chi2/dof > 3), so
  a curvature there may be a slice of a periodic TTV.
Writes results/<name>/curvature_scan.csv and curvature_top.png.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
C_MS = 299792458.0
YEAR_MS = 86400e3 * 365.25


def wlsq(X, y, e):
    W = 1 / e**2
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    p = cov @ (X.T @ (W * y))
    return p, cov, float(np.sum(((y - X @ p) / e) ** 2))


def poly(n, deg):
    return np.vander(n, deg + 1, increasing=True)


def kepler_times(target):
    t = pd.read_csv(target / "transit_times.csv")
    t = t[(t.flag == "ok") & np.isfinite(t.tc) & (t.tc_err > 0)]
    n, tc, e = t.epoch.values.astype(float), t.tc.values, t.tc_err.values
    for _ in range(3):
        if len(n) < 8:
            break
        p, _, c2 = wlsq(poly(n, 2), tc, e)
        r = np.abs(tc - poly(n, 2) @ p) / e
        keep = r < 5 * max(1.0, np.sqrt(c2 / (len(n) - 3)))
        if keep.all():
            break
        n, tc, e = n[keep], tc[keep], e[keep]
    return n, tc, e


def scan_one(target, seasons):
    s = json.loads((target / "summary.json").read_text())
    P, t0 = s["period"], s["t0_bkjd"]
    n, tc, e = kepler_times(target)
    if len(n) < 8:
        return None
    # epochs centred on the Kepler data: the quadratic coefficient is then not correlated with the line
    n_ref = np.round(n.mean())
    m = n - n_ref
    p1, cov1, c1 = wlsq(poly(m, 1), tc, e)
    p2, cov2, c2 = wlsq(poly(m, 2), tc, e)
    dof = len(n) - 3
    red = c2 / dof
    infl = np.sqrt(max(1.0, red))
    q_kep, q_kep_err = p2[2], np.sqrt(cov2[2, 2]) * infl
    oc_rms = np.std(tc - poly(m, 2) @ p2)
    sm = seasons.epoch.values - n_ref
    t_obs = t0 + P * seasons.epoch.values + seasons.offset_h.values / 24
    e_obs = np.hypot(seasons.offset_err_h.values / 24, oc_rms if red > 3 else 0.0)

    def pred(p, cov, deg):
        X = poly(sm, deg)
        return X @ p, np.sqrt(np.einsum("ij,jk,ik->i", X, cov, X)) * infl

    l_pred, l_err = pred(p1, cov1, 1)
    q_pred, q_err = pred(p2, cov2, 2)
    chi_line = np.sum((t_obs - l_pred) ** 2 / (e_obs**2 + l_err**2))
    chi_quad = np.sum((t_obs - q_pred) ** 2 / (e_obs**2 + q_err**2))
    # Kepler + TESS together
    M = np.r_[m, sm]
    T = np.r_[tc, t_obs]
    E = np.r_[e * infl, e_obs]
    _, _, a1 = wlsq(poly(M, 1), T, E)
    pa, cova, a2 = wlsq(poly(M, 2), T, E)
    q_all, q_all_err = pa[2], np.sqrt(cova[2, 2]) * np.sqrt(max(1.0, a2 / (len(M) - 3)))
    return {"kepoi_name": target.name, "kic": s["kic"], "period": P, "duration_h": s["template"]["duration_hours"],
            "depth_ppm": s["template"]["depth_ppm"], "n_kepler": len(n), "n_seasons": len(seasons),
            "kepler_chi2_dof": red, "ttv": red > 3, "kepler_oc_rms_min": oc_rms * 1440,
            "q_kep": q_kep * 1440, "q_kep_sig": abs(q_kep) / q_kep_err,
            "tess_offset_last_h": float(seasons.offset_h.values[-1]),
            "kepler_line_pred_last_h": float((l_pred[-1] - t0 - P * seasons.epoch.values[-1]) * 24),
            "kepler_quad_pred_last_h": float((q_pred[-1] - t0 - P * seasons.epoch.values[-1]) * 24),
            "chi2_tess_vs_kepler_line": chi_line, "chi2_tess_vs_kepler_quad": chi_quad,
            "kepler_predicts": bool(chi_quad <= 4 * len(seasons) and chi_line >= 25 * len(seasons)),
            "q_all": q_all * 1440, "q_all_sig": abs(q_all) / q_all_err, "dbic": a1 - a2 - np.log(len(M)),
            "dpdt_ms_yr": 2 * q_all / P * YEAR_MS, "accel_m_s_yr": 2 * q_all / P**2 * C_MS * 365.25}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    args = ap.parse_args()
    out_root = ROOT / "results" / args.name
    summ = pd.read_csv(out_root / "tess_summary.csv")
    summ = summ[summ.offset_h.notna()]
    rows = []
    for koi, seasons in summ.groupby("kepoi_name"):
        r = scan_one(out_root / koi, seasons.sort_values("epoch"))
        if r:
            rows.append(r)
    res = pd.DataFrame(rows).sort_values("q_all_sig", ascending=False)
    res.to_csv(out_root / "curvature_scan.csv", index=False, float_format="%.6g")
    pd.set_option("display.width", 250)
    cols = ["kepoi_name", "period", "depth_ppm", "n_kepler", "n_seasons", "kepler_chi2_dof", "ttv", "q_kep_sig",
            "tess_offset_last_h", "kepler_line_pred_last_h", "kepler_quad_pred_last_h", "kepler_predicts", "q_all_sig", "dbic",
            "dpdt_ms_yr", "accel_m_s_yr"]
    print(f"{len(res)} KOIs; parabola preferred (dBIC > 10): {int((res.dbic > 10).sum())}; "
          f"of them without strong Kepler TTV: {int(((res.dbic > 10) & ~res.ttv).sum())}")
    print(res[res.dbic > 10][cols].round(2).to_string(index=False))
    plot(res[(res.dbic > 10)].head(12), summ, out_root)


def plot(top, summ, out_root):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if top.empty:
        return
    nc = 4
    nr = int(np.ceil(len(top) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(4 * nc, 3 * nr), squeeze=False)
    for ax, (_, r) in zip(axes.flat, top.iterrows()):
        target = out_root / r.kepoi_name
        s = json.loads((target / "summary.json").read_text())
        P, t0 = s["period"], s["t0_bkjd"]
        n, tc, e = kepler_times(target)
        b = pd.DataFrame({"n": n, "oc": (tc - t0 - P * n) * 1440, "e": e * 1440}).groupby(np.floor(n / max(1, len(n) // 12)))
        ax.errorbar(b.n.mean(), b.oc.mean(), yerr=b.oc.std() / np.sqrt(b.oc.count()), fmt="ko", ms=3)
        se = summ[summ.kepoi_name == r.kepoi_name]
        ax.errorbar(se.epoch, se.offset_h * 60, yerr=se.offset_err_h * 60, fmt="rs", ms=4)
        ax.set_title(f"{r.kepoi_name}  dBIC {r.dbic:.0f}{'  TTV' if r.ttv else ''}", fontsize=9)
        ax.set_xlabel("epoch", fontsize=8)
        ax.set_ylabel("O-C [min]", fontsize=8)
    for ax in axes.flat[len(top):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_root / "curvature_top.png", dpi=110)


if __name__ == "__main__":
    main()
