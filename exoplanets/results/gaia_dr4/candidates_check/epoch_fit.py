"""Gaia DR4 epoch astrometry of the two candidates: 5-parameter fit, residuals, and companion injection.

Per transit: mean of the CCD AL centroids used by AGIS (centroid_pos_al, mas), their scatter as the error.
Model (Lindegren et al. 2012): w = da* sin(psi) + dd cos(psi) + plx * f_AL + (pma* sin + pmd cos) * tau,
tau in years from J2017.5. Check: the fit must give back the catalogue parallax and proper motion.
"""
import ast, sys
import numpy as np, pandas as pd
from scipy import stats

def arr(s):
    s = s.strip().strip("[]").replace("\n", " ")
    return np.array([float(x) if x not in ("nan", "True", "False") else (np.nan if x == "nan" else x == "True")
                     for x in s.split()])

d = pd.read_csv("epoch_astrometry.csv", dtype={"source_id": str})
STARS = {"2128172650403721344": ("KIC 9775416", 0.975, 1.8003, 31.3916, -2.8576),
         "2085714875763753600": ("KIC 10556420", 0.923, 5.3727, None, None)}
gs = pd.read_csv("results/gaia_dr4/tables/gaia_source.csv",
                 dtype={"source_id": str}).set_index("source_id")
MJUP = 9.546e-4
rng = np.random.default_rng(3)
out = {}
for sid, (name, mstar, _, _, _) in STARS.items():
    s = d[d.source_id == sid]
    rows = []
    for _, r in s.iterrows():
        w, e = arr(r.centroid_pos_al), arr(r.centroid_pos_error_al)
        u = arr(r.used_by_agis_al).astype(bool)
        psi = np.radians(arr(r.scan_pos_angle))
        tt = arr(r.obs_time_tcb)
        ok = u & np.isfinite(w)
        if ok.sum() < 3:
            continue
        rows.append(dict(t=np.mean(tt[ok]) * 1e-9 / 86400 / 365.25 + 2010.0, w=np.mean(w[ok]),
                         e_ccd=np.sqrt(np.mean(e[ok] ** 2) / ok.sum()), scat=np.std(w[ok], ddof=1) / np.sqrt(ok.sum()),
                         psi=np.mean(psi[ok]), f=r.parallax_factor_al, n=ok.sum()))
    T = pd.DataFrame(rows).sort_values("t")
    tau = T.t.values - 2017.5
    sn, cs = np.sin(T.psi.values), np.cos(T.psi.values)
    A = np.column_stack([sn, cs, T.f.values, tau * sn, tau * cs])
    g = gs.loc[sid]
    for label, err in (("CCD errors", T.e_ccd.values), ("CCD scatter", T.scat.values)):
        W = 1 / err ** 2
        x, *_ = np.linalg.lstsq(A * np.sqrt(W)[:, None], T.w.values * np.sqrt(W), rcond=None)
        res = T.w.values - A @ x
        chi2 = np.sum(res ** 2 * W)
        print(f"{name} [{label}]: {len(T)} transits {T.t.min():.2f}-{T.t.max():.2f}; plx {x[2]:.3f} (cat {g.parallax:.3f}), "
              f"pmra {x[3]:.3f} (cat {g.pmra:.3f}), pmdec {x[4]:.3f} (cat {g.pmdec:.3f}); "
              f"residual rms {res.std()*1000:.0f} uas, median error {np.median(err)*1000:.0f} uas, "
              f"UWE {np.sqrt(chi2/(len(T)-5)):.2f}")
    # noise per transit: residual rms (conservative: includes everything not modelled)
    W = 1 / T.e_ccd.values ** 2
    x, *_ = np.linalg.lstsq(A * np.sqrt(W)[:, None], T.w.values * np.sqrt(W), rcond=None)
    res = T.w.values - A @ x
    sig = res.std(ddof=5)
    out[sid] = (name, mstar, g.parallax, T, A, sig, res)

# companion injection on the real epochs and scan angles, noise = observed residual rms
periods = [100, 200, 313, 550, 1000, 1500, 2000, 3000, 5000, 8000]
masses = [0.5, 1, 2, 3, 5, 10, 20, 30, 80]
for sid, (name, mstar, plx, T, A, sig, res) in out.items():
    n = len(T)
    P_ = np.eye(n) - A @ np.linalg.pinv(A)
    chi2_obs = np.sum(res ** 2) / sig ** 2
    print(f"\n{name}: noise per transit {sig*1000:.0f} uas; companion excluded if UWE rises above 1.4 (fraction of orientations)")
    print("P [d]  " + " ".join(f"{m:>6}MJ" for m in masses))
    lim = {}
    for Pd in periods:
        row = []
        for mj in masses:
            m2 = mj * MJUP
            a_au = ((mstar + m2) * (Pd / 365.25) ** 2) ** (1 / 3)
            alpha = a_au * m2 / (mstar + m2) * plx
            hits = 0
            for _ in range(300):
                ph = rng.uniform(0, 2 * np.pi); inc = np.arccos(rng.uniform(-1, 1)); Om = rng.uniform(0, 2 * np.pi)
                uu = 2 * np.pi * (T.t.values - 2017.5) * 365.25 / Pd + ph
                xx, yy = np.cos(uu), np.sin(uu) * np.cos(inc)
                dra = alpha * (xx * np.cos(Om) - yy * np.sin(Om)); ddec = alpha * (xx * np.sin(Om) + yy * np.cos(Om))
                sigl = dra * np.sin(T.psi.values) + ddec * np.cos(T.psi.values)
                r = P_ @ (res + sigl)
                hits += np.sqrt(np.sum(r ** 2) / sig ** 2 / (n - 5)) > 1.4
            row.append(hits / 300)
        lim[Pd] = next((m for m, f in zip(masses, row) if f >= 0.9), None)
        print(f"{Pd:5d}  " + " ".join(f"{f:8.2f}" for f in row))
    print("90%-orientation limit [M_Jup] by period: " + ", ".join(f"{p} d: {('<'+str(m)) if m else '>80'}" for p, m in lim.items()))

# orbit search in the residuals: 5 params + circular orbit (4 linear terms) on a period grid
print("\nOrbit search (circular, 5+4 linear parameters), noise = residual rms:")
for sid, (name, mstar, plx, T, A, sig, res) in out.items():
    t = T.t.values; sn, cs = np.sin(T.psi.values), np.cos(T.psi.values)
    Pg = np.geomspace(30, 6000, 4000)
    def best(wv):
        chi0 = np.sum((wv - A @ np.linalg.lstsq(A, wv, rcond=None)[0]) ** 2)
        dbest, pbest = 0, None
        for Pd in Pg:
            u = 2 * np.pi * (t - 2017.5) * 365.25 / Pd
            B = np.column_stack([A, sn * np.cos(u), sn * np.sin(u), cs * np.cos(u), cs * np.sin(u)])
            r = wv - B @ np.linalg.lstsq(B, wv, rcond=None)[0]
            dc = (chi0 - np.sum(r ** 2)) / sig ** 2
            if dc > dbest: dbest, pbest = dc, Pd
        return dbest, pbest
    dobs, pobs = best(T.w.values)
    # false-alarm level: same search on noise-only data (residuals shuffled among transits)
    fake = []
    model = A @ np.linalg.lstsq(A, T.w.values, rcond=None)[0]
    for k in range(100):
        fake.append(best(model + rng.permutation(res))[0])
    fap = np.mean(np.array(fake) >= dobs)
    print(f"  {name}: best dchi2 {dobs:.1f} at P = {pobs:.0f} d; noise-only searches: median {np.median(fake):.1f}, "
          f"99th pct {np.percentile(fake, 99):.1f}; FAP {fap:.2f}")
