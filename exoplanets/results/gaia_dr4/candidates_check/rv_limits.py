"""Per-transit Gaia DR4 RVs of the two candidates: constancy test and limits on a companion.

A circular orbit (P, K, random phase) with a free systemic velocity is excluded when its chi2 exceeds the
best constant model by > 9 for 95% of phases. K is converted to M2 sin i with the FLAME mass.
Epochs flagged invalid or with rv_outlier_probability > 0.3 are dropped (and listed).
"""
import numpy as np, pandas as pd
from scipy import stats

d = pd.read_csv("rvs_epoch_single.csv", dtype={"source_id": str})
STARS = {"2128172650403721344": ("KIC 9775416", 0.975), "2085714875763753600": ("KIC 10556420", 0.923)}
G = 6.674e-11; MSUN = 1.989e30; MJUP = 1.898e27
periods = np.array([100, 200, 313, 550, 1000, 1500, 2000, 3000, 5000])
rng = np.random.default_rng(2)

for sid, (name, mstar) in STARS.items():
    s = d[d.source_id == sid].sort_values("obs_time_rv")
    bad = (~s.rv_validity_flag.astype(bool)) | (s.rv_outlier_probability.fillna(0) > 0.3)
    print(f"\n=== {name}: {len(s)} epochs, dropped {bad.sum()}: " +
          ", ".join(f"t={t:.0f} rv={v:+.1f}+-{e:.1f} (p_out {p})" for t, v, e, p in
                    s[bad][["obs_time_rv", "radial_velocity", "radial_velocity_error", "rv_outlier_probability"]].values))
    s = s[~bad]
    t, v, e = s.obs_time_rv.values, s.radial_velocity.values, s.radial_velocity_error.values
    w = 1 / e**2
    mu = np.sum(w * v) / np.sum(w)
    chi2 = np.sum(((v - mu) / e) ** 2); n = len(v)
    print(f"  {n} epochs over {t.max()-t.min():.0f} d; mean {mu:.2f} km/s, rms {v.std():.2f}, median error {np.median(e):.2f}; "
          f"chi2 {chi2:.1f} / {n-1} dof, p = {stats.chi2.sf(chi2, n-1):.3f}")
    Ks = np.geomspace(0.2, 30, 60)
    print("  P [d]   K_lim [km/s]   M2 sin i limit [M_Jup]")
    for P in periods:
        klim = np.nan
        for K in Ks:
            excl = 0
            for ph in rng.uniform(0, 2 * np.pi, 200):
                m = K * np.sin(2 * np.pi * t / P + ph)
                r = v - m
                mu2 = np.sum(w * r) / np.sum(w)
                excl += np.sum(((r - mu2) / e) ** 2) - chi2 > 9
            if excl / 200 >= 0.95:
                klim = K; break
        # M2 sin i from K (circular, M2 << M*: iterate once)
        Ps = P * 86400
        m2 = klim * 1e3 * (Ps / (2 * np.pi * G)) ** (1 / 3) * (mstar * MSUN) ** (2 / 3)
        m2 = klim * 1e3 * (Ps / (2 * np.pi * G)) ** (1 / 3) * (mstar * MSUN + m2) ** (2 / 3)
        print(f"  {P:5.0f}   {klim:6.2f}        {m2/MJUP:7.0f}")
