"""Transit fit of single dips and what the shape says about the orbit.

    .venv/bin/python scripts/single_fit.py <out_dir> <kic> <tc_bkjd> [<kic> <tc> ...]

For each dip: the Kepler PDC long-cadence light curve within +-2.5 d (cached by
ttv.lightcurve.load_kepler), batman model supersampled over the 29.4-min cadence with a
quadratic baseline fitted jointly, quadratic limb darkening fixed at u = (0.40, 0.25)
(Kepler band, Sun-like star); free t0, Rp/R*, b, a/R* at a reference period of 1000 d; emcee.
One transit measures the speed of the planet across the star, so (a/R*) scales with P: a
star that gives this shape on a circular orbit has rho_circ(P) = 3 pi (a/R*)_ref^3 P /
(G Pref^3). With the Gaia DR3 FLAME density (DR25 mass and radius if FLAME has none) this
gives P_circ, the period of a circular orbit with this transit. Also printed: the periods
that the data cannot exclude, i.e. no other transit t0 + n P lands on Kepler data where it
would have been seen (>= 70% of the in-transit cadences present), for P up to 3000 d.
Writes <out_dir>/single_fit.csv and single_fit.png (scripts/kic4640452_fit.py is the
same fit for one star with the full write-up).
"""
import sys
from pathlib import Path

import batman
import emcee
import matplotlib
import numpy as np
import pandas as pd
import requests

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from ttv.lightcurve import load_kepler  # noqa: E402

PREF = 1000.0
U = [0.40, 0.25]
RHO_SUN = 1.408
G = 6.674e-8
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def star(kic):
    """Mass, radius and density (solar) from Gaia DR3 FLAME, else from DR25."""
    from astropy.io import fits
    p = sorted((ROOT / "data" / "tpf").glob(f"kplr{kic:09d}-*_lpd-targ.fits.gz"))[0]
    h = fits.getheader(p, 0)
    q = ("SELECT TOP 1 a.mass_flame, a.radius_flame, g.phot_g_mean_mag, g.ruwe FROM gaiadr3.gaia_source g JOIN "
         "gaiadr3.astrophysical_parameters a USING (source_id) WHERE 1=CONTAINS(POINT(g.ra,g.dec), "
         f"CIRCLE({h['RA_OBJ']},{h['DEC_OBJ']},{3 / 3600})) ORDER BY g.phot_g_mean_mag")
    try:
        t = requests.post(GAIA, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60).text
        m, r, g, ruwe = (float(x) if x else np.nan for x in t.strip().splitlines()[1].split(","))
    except Exception:                                            # noqa: BLE001
        m = r = g = ruwe = np.nan
    src = "Gaia FLAME"
    if not (np.isfinite(m) and np.isfinite(r)):
        d = pd.read_csv(ROOT / "data" / "dr25_stellar.csv")
        d = d[d.kepid == kic].iloc[0]
        m, r, src = d.mass, d.radius, "DR25"
    return dict(mass=m, radius=r, rho=m / r**3, source=src, gaia_g=g, ruwe=ruwe)


def model(p, t, tc):
    t0, k, b, a_ref, c0, c1, c2 = p
    pm = batman.TransitParams()
    pm.t0, pm.per, pm.rp, pm.a = t0, PREF, k, a_ref
    pm.inc = np.degrees(np.arccos(b / a_ref))
    pm.ecc, pm.w, pm.u, pm.limb_dark = 0.0, 90.0, U, "quadratic"
    m = batman.TransitModel(pm, t, supersample_factor=15, exp_time=0.020434)
    x = t - tc
    return m.light_curve(pm) * (c0 + c1 * x + c2 * x * x)


def lnprob(p, t, f, s, tc):
    t0, k, b, a_ref = p[:4]
    if not (abs(t0 - tc) < 0.3 and 0.003 < k < 0.3 and 0 <= b < 1 + k and 5 < a_ref < 3000):
        return -np.inf
    r = (f - model(p, t, tc)) / s
    return -0.5 * np.sum(r * r)


def allowed_periods(t_all, tc, dur_d):
    periods = np.arange(20, 3000, 0.02)
    ok = np.ones(len(periods), bool)
    ts = np.sort(t_all)
    need = 0.7 * dur_d / 0.020434
    for i, P in enumerate(periods):
        for n in range(-int((tc - ts[0]) / P) - 1, int((ts[-1] - tc) / P) + 2):
            if n == 0:
                continue
            c = tc + n * P
            lo, hi = np.searchsorted(ts, [c - dur_d / 2, c + dur_d / 2])
            if hi - lo >= need:
                ok[i] = False
                break
    return periods, ok


def fit(kic, tc, rng):
    lc = load_kepler(kic)
    T, F = lc["time"], lc["flux"]
    m = (np.abs(T - tc) < 2.5) & np.isfinite(F)
    t, f = T[m], F[m] / np.nanmedian(F[m])
    oot = np.abs(t - tc) > 0.6
    sig = np.std(f[oot] - np.polyval(np.polyfit(t[oot] - tc, f[oot], 2), t[oot] - tc))
    s = np.full_like(f, sig)
    p0 = np.array([tc, 0.025, 0.4, 200.0, 1.0, 0.0, 0.0])
    nw = 40
    start = p0 + rng.normal(0, 1, (nw, 7)) * np.array([0.01, 0.003, 0.1, 30, 1e-5, 1e-5, 1e-5])
    start[:, 2] = np.abs(start[:, 2])
    sam = emcee.EnsembleSampler(nw, 7, lnprob, args=(t, f, s, tc))
    sam.run_mcmc(start, 8000, progress=False)
    ch = sam.get_chain(discard=3000, thin=10, flat=True)
    lp = sam.get_log_prob(discard=3000, thin=10, flat=True)
    best = ch[np.argmax(lp)]
    k, b, a_ref = ch[:, 1], ch[:, 2], ch[:, 3]
    inc = np.arccos(b / a_ref)
    t14 = PREF / np.pi * np.arcsin(np.clip(np.sqrt(np.clip((1 + k) ** 2 - b**2, 0, None)) / a_ref / np.sin(inc), 0, 1)) * 24
    st = star(kic)
    rho_ref = 3 * np.pi * a_ref**3 / (G * (PREF * 86400) ** 2) / RHO_SUN
    p_circ = PREF * st["rho"] / rho_ref
    chi_flat = np.sum(((f - np.polyval(np.polyfit(t - tc, f, 2), t - tc)) / s) ** 2)
    chi_tr = np.sum(((f - model(best, t, tc)) / s) ** 2)
    periods, ok = allowed_periods(T[np.isfinite(F)], np.median(ch[:, 0]), np.median(t14) / 24)
    q = lambda x: np.percentile(x, [16, 50, 84])
    first = periods[ok][0] if ok.any() else np.nan
    res = dict(kic=kic, tc=float(np.median(ch[:, 0])), depth_ppm=float(np.median(k**2) * 1e6),
               rp_earth=float(np.median(k) * st["radius"] * 109.08), b=float(np.median(b)),
               t14_h=float(np.median(t14)), t14_lo=float(q(t14)[0]), t14_hi=float(q(t14)[2]),
               dchi2=float(chi_flat - chi_tr), star_radius=st["radius"], star_mass=st["mass"], rho_star=st["rho"],
               star_source=st["source"], ruwe=st["ruwe"],
               p_circ=float(np.median(p_circ)), p_circ_lo=float(q(p_circ)[0]), p_circ_hi=float(q(p_circ)[2]),
               p_min_allowed=float(first), frac_allowed_lt_p_circ_hi=float(ok[periods < q(p_circ)[2]].mean())
               if (periods < q(p_circ)[2]).any() else np.nan)
    return res, (t, f, best)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    a = sys.argv[2:]
    cases = [(int(a[k]), float(a[k + 1])) for k in range(0, len(a), 2)]
    rng = np.random.default_rng(3)
    rows = []
    fig, axes = plt.subplots(len(cases), 1, figsize=(9, 2.6 * len(cases)), squeeze=False)
    for (kic, tc), ax in zip(cases, axes[:, 0]):
        r, (t, f, best) = fit(kic, tc, rng)
        rows.append(r)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
        base = np.polyval([best[6], best[5], best[4]], t - tc)
        ax.plot(t - tc, (f / base - 1) * 1e6, ".", ms=2, color="gray")
        tt = np.linspace(t.min(), t.max(), 3000)
        ax.plot(tt - tc, (model(best, tt, tc) / np.polyval([best[6], best[5], best[4]], tt - tc) - 1) * 1e6, "r-")
        ax.set_title(f"KIC {kic} at {r['tc']:.3f}: {r['depth_ppm']:.0f} ppm, T14 {r['t14_h']:.1f} h, b {r['b']:.2f}, "
                     f"Rp {r['rp_earth']:.1f} R_E; P_circ {r['p_circ']:.0f} ({r['p_circ_lo']:.0f}-{r['p_circ_hi']:.0f}) d; "
                     f"allowed P >= {r['p_min_allowed']:.0f} d", fontsize=8)
        ax.set_ylim(-3 * r["depth_ppm"], 1.5 * r["depth_ppm"])
    fig.tight_layout(); fig.savefig(out / "single_fit.png", dpi=80)
    pd.DataFrame(rows).to_csv(out / "single_fit.csv", index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
