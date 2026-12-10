"""Gaia DR4 epoch astrometry: does Kepler-74 accelerate on the sky?

Per transit: mean of the CCD AL centroids used by AGIS (as in ../candidates_check/epoch_fit.py).
Models (AL abscissa w, tau = t - 2017.5 yr):
  5p: da* sin psi + dd cos psi + plx f_AL + (pma sin psi + pmd cos psi) tau
  7p: + 0.5 (ga sin psi + gd cos psi) tau^2                   (constant acceleration)
  9p: + (1/6) (ja sin psi + jd cos psi) tau^3                  (changing acceleration)
Control: KOI-6017, where DR4 has a JerkColour acceleration solution (significance 18.8).
Kepler-74 prediction: line-of-sight acceleration 0.292 km/s/yr from dP/dt = -617 ms/yr.
"""
import numpy as np, pandas as pd

def arr(s):
    s = str(s).strip().strip("[]").replace("\n", " ")
    return np.array([float(x) if x not in ("True", "False") else float(x == "True") for x in s.split()])

gs = pd.read_csv("../tables/gaia_source.csv", dtype={"source_id": str}).set_index("source_id")
acc = pd.read_csv("../tables/nss_acceleration_astro.csv", dtype={"source_id": str}).set_index("source_id")
STARS = {"2077586873492185344": ("Kepler-74", "epoch_astrometry_kepler74.csv"),
         "2053604669465240704": ("KOI-6017", "epoch_astrometry_koi6017.csv")}
rng = np.random.default_rng(7)
K = 4.74047  # km/s per (mas/yr) per kpc ... a[km/s/yr] = 4.74047 * g[mas/yr^2] / plx[mas]

for sid, (name, fn) in STARS.items():
    d = pd.read_csv(fn, dtype={"source_id": str})
    rows = []
    for _, r in d.iterrows():
        w, e, u = arr(r.centroid_pos_al), arr(r.centroid_pos_error_al), arr(r.used_by_agis_al).astype(bool)
        psi, tt = np.radians(arr(r.scan_pos_angle)), arr(r.obs_time_tcb)
        ok = u & np.isfinite(w)
        if ok.sum() < 3: continue
        rows.append(dict(t=np.mean(tt[ok]) * 1e-9 / 86400 / 365.25 + 2010.0, w=np.mean(w[ok]),
                         e=np.sqrt(np.mean(e[ok] ** 2) / ok.sum()), psi=np.mean(psi[ok]), f=r.parallax_factor_al))
    T = pd.DataFrame(rows).sort_values("t")
    tau, sn, cs = T.t.values - 2017.5, np.sin(T.psi.values), np.cos(T.psi.values)
    A5 = np.column_stack([sn, cs, T.f.values, tau * sn, tau * cs])
    A7 = np.column_stack([A5, 0.5 * tau**2 * sn, 0.5 * tau**2 * cs])
    A9 = np.column_stack([A7, tau**3 / 6 * sn, tau**3 / 6 * cs])
    g = gs.loc[sid]; plx = g.parallax
    # noise per transit from the 5p residuals (conservative: absorbs everything unmodelled)
    x5 = np.linalg.lstsq(A5, T.w.values, rcond=None)[0]; r5 = T.w.values - A5 @ x5
    sig = r5.std(ddof=5)
    def fit(A):
        x, *_ = np.linalg.lstsq(A, T.w.values, rcond=None)
        r = T.w.values - A @ x; C = np.linalg.inv(A.T @ A) * sig**2
        return x, np.sqrt(np.diag(C)), np.sum(r**2) / sig**2, C
    x5, e5, c5, _ = fit(A5); x7, e7, c7, C7 = fit(A7); x9, e9, c9, C9 = fit(A9)
    print(f"\n{name}: {len(T)} transits {T.t.min():.2f}-{T.t.max():.2f}, G {g.phot_g_mean_mag:.2f}, plx {plx:.3f} mas "
          f"(fit {x5[2]:.3f}); pm fit {x5[3]:.3f}/{x5[4]:.3f} (cat {g.pmra:.3f}/{g.pmdec:.3f}); residual rms {sig*1000:.0f} uas")
    ga, gd = x7[5], x7[6]; gtot = np.hypot(ga, gd)
    chi_acc = np.array([ga, gd]) @ np.linalg.inv(C7[5:7, 5:7]) @ np.array([ga, gd])
    print(f"  7p acceleration: ga {ga:.4f}+-{e7[5]:.4f}, gd {gd:.4f}+-{e7[6]:.4f} mas/yr^2; |g| {gtot:.4f} "
          f"= {K*gtot/plx:.3f} km/s/yr; dchi2 vs 5p {c5-c7:.1f} (2 dof)")
    print(f"  9p: dchi2 vs 7p {c7-c9:.1f}; ga {x9[5]:.4f}+-{e9[5]:.4f}, gd {x9[6]:.4f}+-{e9[6]:.4f}, "
          f"jerk {x9[7]:.4f}+-{e9[7]:.4f}, {x9[8]:.4f}+-{e9[8]:.4f} mas/yr^3")
    if sid in acc.index:
        a = acc.loc[sid]
        print(f"  DR4 catalogue: ga {a.acceleration_ra:.4f}+-{a.acceleration_ra_error:.4f}, gd {a.acceleration_dec:.4f}+-"
              f"{a.acceleration_dec_error:.4f}; jerk {a.derivative_acceleration_ra:.4f}, {a.derivative_acceleration_dec:.4f} "
              f"({a.solution_type}, significance {a.significance:.1f})")
    if name == "Kepler-74":
        # upper limit on the sky-plane acceleration: 95% of |g| from Monte Carlo on the 7p covariance
        draws = rng.multivariate_normal([ga, gd], C7[5:7, 5:7], 200000)
        g95 = np.percentile(np.hypot(*draws.T), 95)
        # a noiseless-truth limit: largest |g| still consistent (dchi2 < 5.99) in the worst direction
        lim = np.sqrt(5.99 / np.linalg.eigvalsh(np.linalg.inv(C7[5:7, 5:7])).min())
        a_los = 0.292; a_sky95 = K * lim / plx
        th = np.degrees(np.arctan(a_sky95 / a_los))
        print(f"  95% upper limit on sky-plane acceleration: {lim:.4f} mas/yr^2 (any direction) = {a_sky95:.3f} km/s/yr")
        print(f"  needed: a_los {a_los} km/s/yr -> sky part a_los*tan(theta). Allowed only theta < {th:.0f} deg from the "
              f"line of sight; isotropic probability {1-np.cos(np.radians(th)):.3f}")
        # same question with the 9p model (acceleration allowed to change)
        lim9 = np.sqrt(5.99 / np.linalg.eigvalsh(np.linalg.inv(C9[5:7, 5:7])).min())
        th9 = np.degrees(np.arctan(K * lim9 / plx / a_los))
        print(f"  with jerk free (9p): limit {lim9:.4f} mas/yr^2 = {K*lim9/plx:.3f} km/s/yr -> theta < {th9:.0f} deg, "
              f"probability {1-np.cos(np.radians(th9)):.3f}")
