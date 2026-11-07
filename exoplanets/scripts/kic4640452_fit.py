"""Single-transit fit of KIC 4640452 (BKJD 1589.45) and what the shape says about the orbit.

    .venv/bin/python scripts/kic4640452_fit.py

Kepler long cadence near the dip (BKJD 1586.8-1591.0, end of the data), batman model
supersampled over the 29.4-min cadence, quadratic baseline fitted jointly, limb darkening
fixed (Claret 2011, Kepler band, Teff 6350 K, log g 4.1: u = 0.30, 0.31). Free: t0, Rp/R*,
b, a/R* at a reference period of 1000 d, three baseline terms; emcee.
For one transit only the speed of the planet across the star is measured, so (a/R*) scales
as P: the density of a star that would give this shape on a circular orbit is
rho_circ(P) = 3 pi (a/R*)_ref^3 P / (G Pref^3). Compared with the Gaia FLAME density, this
gives the period of a circular orbit, or for a longer period the eccentricity needed
(rho_circ / rho_star)^(1/3) = (1 + e sin w) / sqrt(1 - e^2).
Writes results/single_events/kic4640452/fit.json, fit.png.
"""
import json
import sys
from pathlib import Path

import batman
import emcee
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from ttv.lightcurve import load_kepler  # noqa: E402

OUT = ROOT / "results" / "single_events" / "kic4640452"
PREF = 1000.0
U = [0.30, 0.31]
RHO_SUN = 1.408                      # g/cm^3
G = 6.674e-8
RHO_STAR = 1.113 / 1.579**3                 # Gaia DR3 FLAME mass and radius, in rho_sun
R_STAR = 1.579


def data():
    lc = load_kepler(4640452)
    t, f, e = lc["time"], lc["flux"], lc["flux_err"]
    m = (t > 1586.8) & (t < 1591.1) & np.isfinite(f)
    t, f, e = t[m], f[m], e[m]
    med = np.median(f)
    return t, f / med, e / med


def model(p, t):
    t0, k, b, a_ref, c0, c1, c2 = p
    pm = batman.TransitParams()
    pm.t0, pm.per, pm.rp, pm.a = t0, PREF, k, a_ref
    pm.inc = np.degrees(np.arccos(b / a_ref))
    pm.ecc, pm.w, pm.u, pm.limb_dark = 0.0, 90.0, U, "quadratic"
    m = batman.TransitModel(pm, t, supersample_factor=15, exp_time=0.020434)
    x = t - 1589.45
    return m.light_curve(pm) * (c0 + c1 * x + c2 * x * x)


def lnprob(p, t, f, s):
    t0, k, b, a_ref = p[:4]
    if not (1589.2 < t0 < 1589.7 and 0.005 < k < 0.3 and 0 <= b < 1 + k and 20 < a_ref < 2000):
        return -np.inf
    r = (f - model(p, t)) / s
    return -0.5 * np.sum(r * r)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t, f, e = data()
    oot = np.abs(t - 1589.45) > 0.4
    sig = np.std(f[oot] - np.polyval(np.polyfit(t[oot] - 1589.45, f[oot], 2), t[oot] - 1589.45))
    s = np.full_like(f, sig)
    p0 = np.array([1589.45, 0.027, 0.5, 300.0, 1.0, 0.0, 0.0])
    nw, nd = 40, len(p0)
    rng = np.random.default_rng(1)
    start = p0 + rng.normal(0, 1, (nw, nd)) * np.array([0.01, 0.002, 0.1, 30, 1e-5, 1e-5, 1e-5])
    start[:, 2] = np.abs(start[:, 2])
    sam = emcee.EnsembleSampler(nw, nd, lnprob, args=(t, f, s))
    sam.run_mcmc(start, 15000, progress=False)
    ch = sam.get_chain(discard=5000, thin=10, flat=True)
    lp = sam.get_log_prob(discard=5000, thin=10, flat=True)
    best = ch[np.argmax(lp)]
    t0, k, b, a_ref = ch[:, 0], ch[:, 1], ch[:, 2], ch[:, 3]
    inc = np.arccos(b / a_ref)
    t14 = PREF / np.pi * np.arcsin(np.sqrt((1 + k) ** 2 - b**2) / a_ref / np.sin(inc)) * 24
    depth = k**2
    rho_ref = 3 * np.pi * a_ref**3 / (G * (PREF * 86400) ** 2) / RHO_SUN          # rho_circ at Pref, rho_sun
    p_circ = PREF * RHO_STAR / rho_ref                                              # period with rho_circ = rho_star
    rp = k * R_STAR * 109.08
    q = lambda x: np.percentile(x, [16, 50, 84])
    res = {"n_points": int(len(t)), "sigma_ppm": sig * 1e6,
           "t0_bkjd": q(t0).tolist(), "rp_rs": q(k).tolist(), "b": q(b).tolist(), "t14_h": q(t14).tolist(),
           "depth_k2_ppm": (q(depth) * 1e6).tolist(), "rp_earth": q(rp).tolist(),
           "rho_star_gaia": RHO_STAR, "p_circular_d": q(p_circ).tolist(),
           "p_circular_lt_525_frac": float(np.mean(p_circ < 525)),
           "b_gt_0.8_frac": float(np.mean(b > 0.8)), "grazing_frac": float(np.mean(b > 1 - k)),
           "chi2_transit": float(np.sum(((f - model(best, t)) / s) ** 2)),
           "chi2_flat": float(np.sum(((f - np.polyval(np.polyfit(t - 1589.45, f, 2), t - 1589.45)) / s) ** 2))}
    # eccentricity needed for P = 525, 1000, 2000 d: (rho_circ/rho_star)^(1/3) = g
    for P in (525, 1000, 2000):
        g = (rho_ref * P / PREF / RHO_STAR) ** (1 / 3)
        res[f"g_at_{P}d"] = q(g).tolist()
        res[f"e_min_at_{P}d"] = q((g**2 - 1) / (g**2 + 1)).tolist()       # e sin w = e, w = 90 deg
    (OUT / "fit.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))

    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    base = np.polyval([best[6], best[5], best[4]], t - 1589.45)
    ax[0].plot(t, (f / base - 1) * 1e6, ".", color="gray", ms=3)
    tt = np.linspace(t.min(), t.max(), 3000)
    bb = np.polyval([best[6], best[5], best[4]], tt - 1589.45)
    ax[0].plot(tt, (model(best, tt) / bb - 1) * 1e6, "r-")
    ax[0].axvline(1591.0118, color="k", ls=":", lw=1)
    ax[0].set_xlabel("BKJD"); ax[0].set_ylabel("ppm"); ax[0].set_title("KIC 4640452, end of Kepler data (dotted)")
    ax[1].hist2d(b, t14, bins=50, cmap="Greys")
    ax[1].set_xlabel("b"); ax[1].set_ylabel("T14 [h]"); ax[1].set_title("posterior")
    fig.tight_layout(); fig.savefig(OUT / "fit.png", dpi=90)


if __name__ == "__main__":
    main()
