"""Kepler-74 b (K00200.01): why do its TESS transits come early?

    .venv/bin/python scripts/kepler74_analysis.py

Needs results/tess_followup/K00200.01 (scripts/tess_sample.py), the cached Holczer et al. 2016
table (data/holczer/holczer_t3_sel.csv, scripts/select_holczer.py) and the published radial
velocities (samples/kepler74_rv_hebrard2013.csv, Hebrard et al. 2013, Table 2). Steps:
1. the curvature of the Kepler O-C in our times and in Holczer's independent times;
2. robustness: one Kepler year left out at a time; O-C against the local slope of the light
   curve (spot crossings would correlate);
3. transit shape: duration and depth per Kepler year and in TESS (stacked at the season offsets);
4. the published RVs with a free linear trend, profiled over the trend;
5. light travel time in a circular orbit around a companion, over a grid of periods P3:
   chi^2, minimum companion mass, the velocity change it implies; forecasts for 2027-28.
Writes results/kepler74/analysis.json and oc_models.png.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from ttv import BKJD_OFFSET

SRC = ROOT / "results/tess_followup/K00200.01"
OUT = ROOT / "results/kepler74"
C_AU_DAY = 173.144633          # speed of light, AU per day
C_MS = 299792458.0
M_STAR = 1.18                  # Msun, Hebrard et al. 2013
BAD_EPOCH = 38                 # one Kepler time 55 sigma off (a glitch in the data)


def wlsq(X, y, e):
    W = 1 / e**2
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    p = cov @ (X.T @ (W * y))
    return p, cov, float(np.sum(((y - X @ p) / e) ** 2))


def poly(n, deg):
    return np.vander(n, deg + 1, increasing=True)


def ltte_design(n, t, P3, t_ref):
    w = 2 * np.pi / (P3 * 365.25)
    return np.c_[np.ones_like(n), n, np.sin(w * (t - t_ref)), np.cos(w * (t - t_ref))]


def load():
    s = json.loads((SRC / "summary.json").read_text())
    t = pd.read_csv(SRC / "transit_times.csv")
    kep = t[(t.flag == "ok") & (t.epoch != BAD_EPOCH)]
    tess = pd.read_csv(SRC / "tess_seasons.csv")
    tess = tess[tess.flag == "ok"]
    return s, kep, tess


def curvature(s, kep):
    out = {}
    n, tc, e = kep.epoch.values.astype(float), kep.tc.values, kep.tc_err.values
    for name, (nn, y, ee) in {"ours": (n, tc * 1440, e * 1440)}.items():
        out[name] = fit_quad(nn, y, ee)
    h = pd.read_csv(ROOT / "data/holczer/holczer_t3_sel.csv")
    h = h[(h.KOI == 200.01) & (h.Out == 0)]
    hn, hy, he = h.N.values.astype(float), h.oc.values, h.e_oc.values
    p, _, c2 = wlsq(poly(hn, 2), hy, he)
    keep = np.abs(hy - poly(hn, 2) @ p) / he < 5 * np.sqrt(c2 / (len(hn) - 3))
    out["holczer"] = fit_quad(hn[keep], hy[keep], he[keep])
    yr = ((tc - tc.min()) // 365.25).astype(int)
    out["leave_one_year_out"] = {int(k): fit_quad(n[yr != k], tc[yr != k] * 1440, e[yr != k] * 1440)["quad_min"]
                                 for k in np.unique(yr)}
    return out


def fit_quad(n, y, e):
    """y in minutes: chi^2 of a line and a parabola, the quadratic coefficient (min / epoch^2)."""
    _, _, c1 = wlsq(poly(n, 1), y, e)
    p, cov, c2 = wlsq(poly(n, 2), y, e)
    dof = len(n) - 3
    return {"n": len(n), "chi2_line": c1, "chi2_quad": c2, "dof": dof, "quad_min": float(p[2]),
            "quad_err_min": float(np.sqrt(cov[2, 2] * max(1.0, c2 / dof)))}


def spot_test(s, kep):
    from ttv.lightcurve import load_kepler
    lc = load_kepler(s["kic"])
    T, F = lc["time"], lc["flux"]
    dur = s["template"]["duration_hours"] / 24
    n, tc, e = kep.epoch.values.astype(float), kep.tc.values, kep.tc_err.values
    p, _, _ = wlsq(poly(n, 2), tc, e)
    resid = tc - poly(n, 2) @ p
    slopes = []
    for t in tc:
        m = (np.abs(T - t) > 0.6 * dur) & (np.abs(T - t) < 0.6 * dur + 0.5)
        slopes.append(np.polyfit(T[m] - t, F[m], 1)[0] if m.sum() > 10 else np.nan)
    slopes = np.array(slopes)
    g = np.isfinite(slopes)
    return {"corr_slope_vs_oc": float(np.corrcoef(slopes[g], resid[g])[0, 1]), "n": int(g.sum()),
            "flux_rms_1d_ppm": float(np.std(np.interp(np.arange(T.min(), T.max(), 1.0), T, F)) * 1e6)}


def shape(s, kep, tess):
    """Duration (stretch of the Kepler template) and depth scale per Kepler year and for TESS."""
    from tess_sample import load_sectors, rebin
    from ttv.lightcurve import load_kepler, spike_mask
    from ttv.model import TransitTemplate
    P, t0, tp = s["period"], s["t0_bkjd"], s["template"]
    dur = tp["duration_hours"] / 24

    def stack(T, F, tcs, half=0.35):
        xs, ys = [], []
        for tc in tcs:
            m = np.abs(T - tc) < half
            oot = m & (np.abs(T - tc) > 0.6 * dur)
            if oot.sum() < 8 or (m & (np.abs(T - tc) < 0.4 * dur)).sum() < 3:
                continue
            c = np.polyfit(T[oot] - tc, F[oot], 1)
            xs.append(T[m] - tc)
            ys.append(F[m] / np.polyval(c, T[m] - tc))
        return np.concatenate(xs), np.concatenate(ys), len(xs)

    def scan(x, y, tm):
        sig = 1.4826 * np.median(np.abs(y - np.median(y)))
        st = np.arange(0.85, 1.15, 0.002)
        chi, amp = [], []
        for k in st:
            sh = 1 - tm(x, k)
            a = np.sum(sh * (1 - y)) / np.sum(sh * sh)
            chi.append(np.sum((1 - y - a * sh) ** 2) / sig**2)
            amp.append(a)
        chi = np.array(chi)
        i = int(chi.argmin())
        lo = st[chi - chi[i] <= 1]
        sh = 1 - tm(x, st[i])
        return {"stretch": float(st[i]), "stretch_lo": float(lo.min()), "stretch_hi": float(lo.max()),
                "depth_scale": float(amp[i]), "depth_scale_err": float(sig / np.sqrt(np.sum(sh * sh)))}

    out = {}
    lc = load_kepler(s["kic"])
    tmK = TransitTemplate(P, tp["rp"], tp["a"], tp["b"])
    yr = ((kep.tc - kep.tc.min()) // 365.25).astype(int)
    for k in sorted(yr.unique()):
        x, y, nt = stack(lc["time"], lc["flux"], kep.tc[yr == k].values)
        out[f"kepler_year_{k}"] = {"n_transits": nt, **scan(x, y, tmK)}
    offset = {sec: row.offset for _, row in tess.iterrows() for sec in str(row.sectors).split(",")}
    xs, ys, ntot = [], [], 0
    for name, _, e, t, f in load_sectors(s["kic"]):
        if name not in offset:
            continue
        t, f = rebin(t, f, e, 600)
        keep = ~spike_mask(f, tp["depth_ppm"] * 1e-6)
        t, f = t[keep], f[keep]
        tcs = t0 + np.unique(np.round((t - t0) / P)) * P + offset[name]
        x, y, nt = stack(t, f, tcs)
        xs.append(x)
        ys.append(y)
        ntot += nt
    tmT = TransitTemplate(P, tp["rp"], tp["a"], tp["b"], u=(0.32, 0.22), exp_time=600 / 86400)
    out["tess"] = {"n_transits": ntot, **scan(np.concatenate(xs), np.concatenate(ys), tmT)}
    return out


def rv_trend(s):
    """Published RVs: planet (transit ephemeris fixed) + offsets + jitter (SOPHIE) + linear trend,
    circular and eccentric; the likelihood profiled over the trend."""
    rv = pd.read_csv(ROOT / "samples/kepler74_rv_hebrard2013.csv")
    P, tc = s["period"], s["t0_bkjd"] + BKJD_OFFSET
    t, y, e = rv.bjd.values, rv.rv.values * 1e3, rv.err.values * 1e3
    harps = (rv.inst == "HARPS-N").values
    t_mid = t.mean()

    def planet(K, sc, ss):
        ecc, w = sc**2 + ss**2, np.arctan2(ss, sc)
        if ecc >= 0.9:
            return np.full_like(t, 1e6)
        f_tr = np.pi / 2 - w
        E_tr = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(f_tr / 2))
        M = 2 * np.pi * (t - tc) / P + E_tr - ecc * np.sin(E_tr)
        E = M.copy()
        for _ in range(50):
            E = E - (E - ecc * np.sin(E) - M) / (1 - ecc * np.cos(E))
        f = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
        return K * (np.cos(f + w) + ecc * np.cos(w))

    def nll(q, ecc, trend):
        K, vs, vh = q[:3]
        sc, ss = (q[3], q[4]) if ecc else (0.0, 0.0)
        jit = abs(q[-1])
        r = y - planet(K, sc, ss) - np.where(harps, vh, vs) - trend * (t - t_mid) / 365.25
        var = e**2 + np.where(harps, 0.0, jit**2)
        return 0.5 * np.sum(r**2 / var + np.log(var))

    def best(ecc, trend):
        res = None
        for jit in (5, 15, 25, 40):
            for sc in ((0.3, 0.3), (-0.3, 0.3), (0.3, -0.3), (-0.3, -0.3)) if ecc else ((),):
                q0 = [60, 19290, 19356, *sc, jit]
                r = minimize(nll, q0, args=(ecc, trend), method="Nelder-Mead",
                             options={"maxiter": 40000, "xatol": 1e-6, "fatol": 1e-8})
                if res is None or r.fun < res.fun:
                    res = r
        return res.fun

    grid = np.arange(-600, 601, 25.0)
    out = {}
    for ecc in (False, True):
        prof = np.array([best(ecc, g) for g in grid])
        i = int(prof.argmin())
        allowed = grid[prof - prof[i] < 2.0]
        out["eccentric" if ecc else "circular"] = {
            "best_trend_m_s_yr": float(grid[i]), "allowed_2sigma": [float(allowed.min()), float(allowed.max())],
            "dlnL_no_trend": float(best(ecc, 0.0) - prof[i]), "dlnL_at_timing_trend": float(np.interp(-292, grid, prof) - prof[i])}
    return out


def ltte(s, kep, tess):
    P, t0 = s["period"], s["t0_bkjd"]
    n = np.r_[kep.epoch, tess.epoch].astype(float)
    T = np.r_[kep.tc, tess.tc]
    E = np.r_[kep.tc_err, tess.offset_err]
    t_ref = T.mean()
    _, _, chi_line = wlsq(poly(n, 1), T, E)
    pq, covq, chi_q = wlsq(poly(n, 2), T, E)
    yr = 86400e3 * 365.25
    q_err = np.sqrt(covq[2, 2] * chi_q / (len(n) - 3))
    out = {"chi2_line": chi_line, "chi2_quadratic": chi_q, "n": len(n),
           "dPdt_ms_yr": float(2 * pq[2] / P * yr), "dPdt_err_ms_yr": float(2 * q_err / P * yr),
           "accel_m_s_yr": float(2 * pq[2] / P**2 * C_MS * 365.25),
           "accel_err_m_s_yr": float(2 * q_err / P**2 * C_MS * 365.25), "orbits": []}
    t12, t16 = 2456060 - BKJD_OFFSET, 2457389 - BKJD_OFFSET
    forecast_epochs = np.array([898.0, 948.0])
    t_fc = t0 + P * forecast_epochs
    for P3 in (10, 15, 20, 25, 30, 40, 50, 70, 100, 200):
        p, cov, chi = wlsq(ltte_design(n, T, P3, t_ref), T, E)
        w = 2 * np.pi / (P3 * 365.25)
        A = float(np.hypot(p[2], p[3]))                              # days
        a1 = A * C_AU_DAY                                            # AU, projected
        fm = a1**3 / P3**2
        m = np.logspace(-4, 2, 20000)
        m3 = float(m[np.argmin(np.abs(m**3 / (M_STAR + m) ** 2 - fm))])
        vz = lambda tt: C_MS * w * (p[2] * np.cos(w * (tt - t_ref)) - p[3] * np.sin(w * (tt - t_ref)))
        Xf = ltte_design(forecast_epochs, t_fc, P3, t_ref)
        infl = np.sqrt(chi / (len(n) - 4))
        pred = Xf @ p
        err = np.sqrt(np.einsum("ij,jk,ik->i", Xf, cov, Xf)) * infl
        out["orbits"].append({"P3_yr": P3, "chi2": chi, "A_min": A * 1440, "a1sini_AU": a1, "m3_min_Msun": m3,
                              "dRVdt_2012_m_s_yr": float(vz(t12 + 182.6) - vz(t12 - 182.6)),
                              "dRV_2012_2016_m_s": float(vz(t16) - vz(t12)),
                              "forecast_h": [float(x) for x in (pred - t0 - P * forecast_epochs) * 24],
                              "forecast_err_h": [float(x) for x in err * 24],
                              "forecast_bkjd": [float(x) for x in pred]})
    return out


def plot(s, kep, tess, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    P, t0 = s["period"], s["t0_bkjd"]
    fig, ax = plt.subplots(figsize=(10, 5))
    b = kep.groupby(kep.epoch // 15)
    ax.errorbar(b.tc.mean(), (b.tc.mean() - t0 - P * b.epoch.mean()) * 24 * 60,
                yerr=b.tc_err.apply(lambda x: np.sqrt(np.sum(x**2)) / len(x)) * 1440, fmt="ko", ms=3, label="Kepler (15 transits per point)")
    ax.errorbar(tess.tc, tess.offset * 1440, yerr=tess.offset_err * 1440, fmt="rs", ms=5, label="TESS seasons")
    n = np.r_[kep.epoch, tess.epoch].astype(float)
    T = np.r_[kep.tc, tess.tc]
    E = np.r_[kep.tc_err, tess.offset_err]
    grid_n = np.linspace(0, 960, 500)
    grid_t = t0 + P * grid_n
    for P3 in (20, 30, 100):
        p, _, _ = wlsq(ltte_design(n, T, P3, T.mean()), T, E)
        ax.plot(grid_t, (ltte_design(grid_n, grid_t, P3, T.mean()) @ p - grid_t) * 1440, lw=1, label=f"light travel time, P3 = {P3} yr")
    ax.axvline(t0 + P * 898, color="gray", ls=":", lw=1)
    ax.set_xlabel("BKJD")
    ax.set_ylabel("O-C from the Kepler linear ephemeris [min]")
    ax.set_title("Kepler-74 b")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "oc_models.png", dpi=130)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s, kep, tess = load()
    res = {"curvature": curvature(s, kep), "spots": spot_test(s, kep), "shape": shape(s, kep, tess),
           "rv": rv_trend(s), "ltte": ltte(s, kep, tess)}
    (OUT / "analysis.json").write_text(json.dumps(res, indent=1))
    plot(s, kep, tess, res)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
