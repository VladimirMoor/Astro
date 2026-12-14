"""Kepler-1541 (KOI-4024, KIC 10714072): is the 130-ppm dip a grazing occultation of a low-mass stellar companion?

    .venv/bin/python scripts/kepler1541_model.py fit        # best fits: binary (both conjunctions) and planet
    .venv/bin/python scripts/kepler1541_model.py mcmc       # emcee posterior of the binary model
    .venv/bin/python scripts/kepler1541_model.py plot

Gaia DR4 gives an SB1 orbit at the transit period (P = 8.4060 +- 0.0027 d, K = 39.2 +- 4.7 km/s, e = 0.13 +- 0.13,
omega = 328.5 +- 43.5 deg) and puts the Kepler dip at the conjunction where the K star is in front of the
companion; Kepler shows the matching Doppler beaming (results/gaia_dr4/koi_hosts/REPORT.md).

Binary model (relative orbit; own frame: +z towards the observer, the companion is in front at omega + nu = 90 deg,
the primary in front at 270 deg; with this frame omega equals the Gaia omega of the primary, because Gaia's
RV = K [cos(nu + omega) + e cos omega] rises through the conjunction where the primary is in front):
  - primary: M1 = 0.886 +- 0.05 Msun, R1 = 0.811 +- 0.04 Rsun (Gaia DR4 FLAME), Teff 5290 K, quadratic limb
    darkening (0.45, 0.20) in the Kepler band;
  - companion: M2 from K, i, M1 and P (K prior 39.2 +- 4.7 km/s); R2 = s_R * R(M2), R(M) for M dwarfs
    (R ~ 0.0753 + 0.7488 M - ... : a smooth fit to Mann et al. 2015, R = 0.38 at 0.4, 0.49 at 0.5, 0.58 at 0.6),
    s_R ~ N(1, 0.1); Teff2(M2) (3400 K at 0.35, 3800 K at 0.55); Kepler-band surface-brightness ratio from
    photon-weighted blackbodies times s_F ~ N(1, 0.3) (blackbodies overestimate the optical flux of M dwarfs);
    limb darkening (0.35, 0.35);
  - orbit: e cos omega, e sin omega with Gaia priors N(0.113, 0.12), N(-0.069, 0.12); cos i free; T0 of the dip free
    (Kepler ephemeris +- few minutes).
  - flux: 1 - (light lost when the primary covers part of the companion) - (light lost when the companion covers
    part of the primary), both from numerical integration over annuli of the covered disc; integrated over the
    29.4-min long cadence (11 sub-samples).
Planet model for comparison: an opaque body (radius ratio p) crossing the primary at phase 0 (b, p, a/R1 free).
Data: PDCSAP long cadence. Around every dip a quadratic fitted to +-0.75 d (excluding +-0.12 d) normalises the flux
(a global running median with a masked hole biased the fold by ~100-200 ppm because of the 5700-ppm, 11.2-d spot
modulation); folded and binned to 5 min. The other conjunction: the same per-epoch normalisation around every phase
0.2-0.8 (step 0.002) gives the measured mean deficit within +-0.75 h; the model deficit at its predicted phase is
compared with it (one extra chi2 term).
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
OUT = ROOT / "results" / "gaia_dr4" / "koi_hosts"
KIC, P, T0 = 10714072, 8.40693068, 133.42739
G = 6.674e-11
MSUN, RSUN, DAY = 1.98892e30, 6.957e8, 86400.0
CAD = 29.4244 / 1440
NSUB = 11
U1 = (0.45, 0.20)
U2 = (0.35, 0.35)
K_OBS, K_ERR = 39.234, 4.684
ECW_P, ESW_P, EC_ERR = 0.113, -0.069, 0.12


# ---------- photometry ----------
def raw():
    from ttv.lightcurve import load_kepler
    d = load_kepler(KIC)
    t, f, q = (np.asarray(d[k], float) for k in ("time", "flux", "quarter"))
    ok = np.isfinite(t) & np.isfinite(f)
    return t[ok], f[ok]


def local_norm(t, f, centre, half=0.75, hole=0.12, deg=2):
    """Per-event normalisation: for every epoch n, a polynomial (deg) fitted to the points within +-half d of
    centre + n P, excluding +-hole d, divides the flux. Returns offsets from the event centre and residuals."""
    n = np.round((t - centre) / P)
    x = t - (centre + n * P)
    xs, rs = [], []
    for k in np.unique(n[np.abs(x) < half]):
        m = (n == k) & (np.abs(x) < half)
        xx, ff = x[m], f[m]
        oot = np.abs(xx) > hole
        if oot.sum() < 25 or (xx[oot] < 0).sum() < 8 or (xx[oot] > 0).sum() < 8:
            continue
        c = np.polyfit(xx[oot], ff[oot], deg)
        xs.append(xx)
        rs.append(ff / np.polyval(c, xx) - 1)
    x, r = np.concatenate(xs), np.concatenate(rs)
    s = 1.4826 * np.median(np.abs(r))
    k = np.abs(r) < 5 * s
    return x[k], r[k]


def dip_data(bin_min=5.0):
    """Phase-folded dip (per-transit quadratic normalisation), binned; times returned as T0 + offset."""
    cache = OUT / "kepler1541_dip.npz"
    if cache.exists():
        d = np.load(cache)
        return d["t"], d["f"], d["e"]
    t, f = raw()
    x, r = local_norm(t, f, T0)
    edges = np.arange(-0.75, 0.75 + 1e-9, bin_min / 1440)
    tt, ff, ee = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x >= a) & (x < b)
        if m.sum() > 5:
            tt.append(T0 + x[m].mean()); ff.append(1 + r[m].mean()); ee.append(r[m].std() / np.sqrt(m.sum()))
    tt, ff, ee = map(np.array, (tt, ff, ee))
    np.savez(cache, t=tt, f=ff, e=ee)
    return tt, ff, ee


def other_table(step=0.002, win_h=1.5):
    """Measured mean flux deficit (ppm) within +-win_h/2 of phase phi (relative to the dip), phi = 0.2..0.8,
    each epoch normalised locally like the dip. Used to bound the eclipse at the other conjunction."""
    cache = OUT / "kepler1541_other.npz"
    if cache.exists():
        d = np.load(cache)
        return d["phi"], d["depth"], d["err"]
    t, f = raw()
    phis = np.arange(0.2, 0.8 + 1e-9, step)
    dep, err = [], []
    for ph in phis:
        x, r = local_norm(t, f, T0 + ph * P, hole=0.1)
        m = np.abs(x) < win_h / 48
        dep.append(-r[m].mean() * 1e6)
        err.append(r[m].std() / np.sqrt(m.sum()) * 1e6)
    phis, dep, err = phis, np.array(dep), np.array(err)
    np.savez(cache, phi=phis, depth=dep, err=err)
    return phis, dep, err


# ---------- physics ----------
def radius_ms(m):
    """M-dwarf radius (Rsun) vs mass (Msun): smooth through Mann et al. 2015 / Boyajian 2012 values."""
    return 0.0282 + 0.935 * m


def teff_ms(m):
    return 2900.0 + 2000.0 * m - 800 * m ** 2      # 3400 K at 0.3, 3640 K at 0.45, 3900 K at 0.6


def sb_ratio(t2, t1=5290.0):
    """Kepler-band (420-900 nm) photon-weighted blackbody surface-brightness ratio."""
    lam = np.linspace(420e-9, 900e-9, 200)
    h, c, k = 6.62607e-34, 2.99792e8, 1.380649e-23

    def phot(T):
        return np.trapezoid(1 / lam ** 4 / np.expm1(h * c / (lam * k * T)), lam)
    return phot(t2) / phot(t1)


def m2_from_k(K, m1, sini, e):
    """Solve the mass function for M2 (Msun)."""
    f = (K * 1e3) ** 3 * (P * DAY) * (1 - e ** 2) ** 1.5 / (2 * np.pi * G) / MSUN
    m2 = 0.3
    for _ in range(50):
        m2 = (f * (m1 + m2) ** 2) ** (1 / 3) / sini
    return m2


def kepler_E(M, e):
    E = M.copy()
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def sky_sep(t, tc_dip, a, e, w, inc):
    """Projected separation (same units as a) and z (+ = companion in front) of the relative orbit.
    tc_dip: time of the conjunction where the primary is in front (omega + nu = 270 deg)."""
    nu_c = np.radians(270.0) - w
    E_c = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu_c / 2), np.sqrt(1 + e) * np.cos(nu_c / 2))
    M_c = E_c - e * np.sin(E_c)
    M = M_c + 2 * np.pi * (t - tc_dip) / P
    E = kepler_E(M, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    r = a * (1 - e ** 2) / (1 + e * np.cos(nu))
    s = np.sin(w + nu)
    d = r * np.sqrt(1 - s ** 2 * np.sin(inc) ** 2)
    z = r * s * np.sin(inc)
    return d, z


NR = 300


def covered_fraction(d, R_occ, R_star, u):
    """Fraction of the limb-darkened flux of a disc of radius R_star covered by an opaque disc of radius R_occ at
    centre distance d (arrays of d). Numerical integration over annuli."""
    d = np.atleast_1d(d)
    out = np.zeros_like(d, dtype=float)
    hit = d < R_occ + R_star
    if not hit.any():
        return out
    rr = (np.arange(NR) + 0.5) / NR                         # in units of R_star
    mu = np.sqrt(1 - rr ** 2)
    I = 1 - u[0] * (1 - mu) - u[1] * (1 - mu) ** 2
    w = I * 2 * rr / NR                                     # weights (sum = normalisation)
    norm = w.sum()
    dd = d[hit][:, None] / R_star
    ro = R_occ / R_star
    r = rr[None, :]
    # fraction of the annulus at radius r inside the occulter
    cosang = (r ** 2 + dd ** 2 - ro ** 2) / (2 * r * dd + 1e-30)
    frac = np.where(cosang <= -1, 1.0, np.where(cosang >= 1, 0.0, np.arccos(np.clip(cosang, -1, 1)) / np.pi))
    inside_all = (dd + r <= ro)
    frac = np.where(inside_all, 1.0, frac)
    out[hit] = (frac * w).sum(axis=1) / norm
    return out


def binary_flux(t, theta, full=False):
    tc, cosi, ecw, esw, K, m1, r1, sR, sF = theta
    e = np.hypot(ecw, esw)
    w = np.arctan2(esw, ecw)
    inc = np.arccos(cosi)
    m2 = m2_from_k(K, m1, np.sin(inc), e)
    r2 = sR * radius_ms(m2)
    L2 = sF * sb_ratio(teff_ms(m2)) * (r2 / r1) ** 2        # flux ratio companion / primary
    a = ((G * (m1 + m2) * MSUN * (P * DAY) ** 2) / (4 * np.pi ** 2)) ** (1 / 3) / RSUN
    off = (np.arange(NSUB) - (NSUB - 1) / 2) / NSUB * CAD
    tt = (t[:, None] + off[None, :]).ravel()
    d, z = sky_sep(tt, tc, a, e, w, inc)
    lost = np.zeros_like(tt)
    beh = z < 0                                             # companion behind: the primary covers it
    lost[beh] = L2 * covered_fraction(d[beh], r1, r2, U2)
    fr = ~beh
    lost[fr] = covered_fraction(d[fr], r2, r1, U1)
    flux = (1 + L2 - lost) / (1 + L2)
    flux = flux.reshape(len(t), NSUB).mean(axis=1)
    if full:
        return flux, dict(e=e, w_deg=np.degrees(w) % 360, inc=np.degrees(inc), m2=m2, r2=r2, L2=L2, a=a,
                          b_dip=None)
    return flux


def planet_flux(t, theta):
    tc, b, p, aR = theta
    off = (np.arange(NSUB) - (NSUB - 1) / 2) / NSUB * CAD
    tt = (t[:, None] + off[None, :]).ravel()
    ph = 2 * np.pi * (tt - tc) / P
    x = aR * np.sin(ph)
    y = b * np.cos(ph)
    d = np.hypot(x, y)
    front = np.cos(ph) > 0
    lost = np.zeros_like(tt)
    lost[front] = covered_fraction(d[front], p, 1.0, U1)
    return (1 - lost).reshape(len(t), NSUB).mean(axis=1)


# ---------- likelihoods ----------
def lnprior_binary(th):
    tc, cosi, ecw, esw, K, m1, r1, sR, sF = th
    if not (0 <= cosi < 0.2 and np.hypot(ecw, esw) < 0.6 and 10 < K < 80 and 0.6 < m1 < 1.2 and 0.6 < r1 < 1.1
            and 0.6 < sR < 1.5 and 0.2 < sF < 2.5 and abs(tc - T0) < 0.05):
        return -np.inf
    return -0.5 * (((ecw - ECW_P) / EC_ERR) ** 2 + ((esw - ESW_P) / EC_ERR) ** 2 + ((K - K_OBS) / K_ERR) ** 2
                   + ((m1 - 0.886) / 0.05) ** 2 + ((r1 - 0.811) / 0.04) ** 2 + ((sR - 1) / 0.1) ** 2
                   + ((sF - 1) / 0.3) ** 2)


def chi2(model, f, e):
    return float(np.sum(((f - model) / e) ** 2))


def other_phase(e, w):
    """Phase of the companion-in-front conjunction (omega + nu = 90) after the dip (omega + nu = 270)."""
    def M(nu):
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
        return E - e * np.sin(E)
    return float(((M(np.radians(90) - w) - M(np.radians(270) - w)) / (2 * np.pi)) % 1)


class Like:
    def __init__(self):
        self.t, self.f, self.e = dip_data()
        self.phi, self.dep, self.err = other_table()
        self.win = np.linspace(-0.75, 0.75, 31) / 24

    def other_term(self, th):
        e = np.hypot(th[2], th[3])
        w = np.arctan2(th[3], th[2])
        ph2 = other_phase(e, w)
        if not (self.phi[0] <= ph2 <= self.phi[-1]):
            return 0.0, ph2, 0.0
        model_def = (1 - binary_flux(th[0] + ph2 * P + self.win, th).mean()) * 1e6
        meas = np.interp(ph2, self.phi, self.dep)
        err = np.interp(ph2, self.phi, self.err)
        return ((model_def - meas) / err) ** 2, ph2, model_def

    def binary(self, th):
        lp = lnprior_binary(th)
        if not np.isfinite(lp):
            return -np.inf
        c2 = chi2(binary_flux(self.t, th), self.f, self.e)
        c2o, _, _ = self.other_term(th)
        return lp - 0.5 * (c2 + c2o)

    def planet(self, th):
        tc, b, p, aR = th
        if not (0 <= b < 1 + p and 0 < p < 0.1 and 2 < aR < 80 and abs(tc - T0) < 0.05):
            return -np.inf
        return -0.5 * chi2(planet_flux(self.t, th), self.f, self.e)


def fit():
    from scipy.optimize import minimize
    L = Like()
    t, f, e = L.t, L.f, L.e
    base = chi2(np.ones_like(f), f, e)
    print(f"{len(t)} dip bins, median error {np.median(e) * 1e6:.1f} ppm; chi2(flat) = {base:.1f}")
    print(f"other-conjunction table: phases {L.phi[0]:.2f}-{L.phi[-1]:.2f}, median error {np.median(L.err):.0f} ppm, "
          f"max deficit {L.dep.max():.0f} ppm at {L.phi[np.argmax(L.dep)]:.3f}")
    nlp = lambda th: -L.binary(th) if np.isfinite(L.binary(th)) else 1e30
    starts = []
    for cosi in np.linspace(0.03, 0.10, 15):
        for esw in (-0.2, -0.12, -0.07, 0.0, 0.07):
            th0 = np.array([T0, cosi, ECW_P, esw, K_OBS, 0.886, 0.811, 1.0, 1.0])
            starts.append((nlp(th0), th0))
    starts.sort(key=lambda x: x[0])
    best = None
    for v0, th0 in starts[:5]:
        r = minimize(nlp, th0, method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-7,
                                                                   fatol=1e-4, adaptive=True))
        if best is None or r.fun < best.fun:
            best = r
    thb = best.x
    fb, info = binary_flux(t, thb, full=True)
    c2b = chi2(fb, f, e)
    c2o, ph2, mdef = L.other_term(thb)
    nlpp = lambda th: -L.planet(th) if np.isfinite(L.planet(th)) else 1e30
    sp = min(((nlpp([T0, b, 0.0125, aR]), [T0, b, 0.0125, aR]) for b in (0.0, 0.4, 0.7, 0.9)
              for aR in (15, 25, 34.8, 50)), key=lambda x: x[0])
    rp = minimize(nlpp, sp[1], method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-8, fatol=1e-4))
    c2p = chi2(planet_flux(t, rp.x), f, e)
    tt = np.linspace(T0 - 0.2, T0 + 0.2, 4001)
    lost = 1 - binary_flux(tt, thb)
    tp_ = 1 - planet_flux(tt, rp.x)
    out = dict(n_bins=len(t), chi2_flat=base,
               binary=dict(chi2_dip=c2b, chi2_other=c2o, dchi2_dip_vs_flat=base - c2b, theta=list(thb),
                           names=["tc", "cosi", "ecosw", "esinw", "K", "m1", "r1", "sR", "sF"],
                           derived={k: float(v) for k, v in info.items() if v is not None},
                           depth_ppm_smeared=float(lost.max() * 1e6),
                           duration_h_smeared=float(np.ptp(tt[lost > 0.05 * lost.max()]) * 24),
                           other_conjunction_phase=ph2, other_conjunction_model_deficit_ppm=mdef,
                           other_conjunction_measured_ppm=float(np.interp(ph2, L.phi, L.dep)),
                           other_conjunction_err_ppm=float(np.interp(ph2, L.phi, L.err)),
                           n_free=9, lnprior=float(lnprior_binary(thb))),
               planet=dict(chi2_dip=c2p, dchi2_dip_vs_flat=base - c2p, theta=list(rp.x), names=["tc", "b", "p", "a/R1"],
                           depth_ppm_smeared=float(tp_.max() * 1e6),
                           duration_h_smeared=float(np.ptp(tt[tp_ > 0.05 * tp_.max()]) * 24), n_free=4))
    print(json.dumps(out, indent=1, default=float))
    (OUT / "kepler1541_fit.json").write_text(json.dumps(out, indent=1, default=float))


def mcmc(nsteps=4000, nwalkers=36):
    import emcee
    L = Like()
    best = json.loads((OUT / "kepler1541_fit.json").read_text())["binary"]["theta"]
    scale = np.array([5e-4, 2e-3, 0.02, 0.02, 2, 0.02, 0.02, 0.05, 0.1])
    rng = np.random.default_rng(1)
    p0 = []
    while len(p0) < nwalkers:
        th = np.array(best) + scale * rng.normal(size=9) * 0.3
        if np.isfinite(L.binary(th)):
            p0.append(th)
    sampler = emcee.EnsembleSampler(nwalkers, 9, L.binary)
    sampler.run_mcmc(np.array(p0), nsteps, progress=False)
    ch = sampler.get_chain(discard=nsteps // 2, flat=True)
    der = []
    for th in ch[:: max(1, len(ch) // 3000)]:
        _, info = binary_flux(np.array([T0]), th, full=True)
        _, ph2, mdef = L.other_term(th)
        tt = np.linspace(T0 - 0.15, T0 + 0.15, 1201)
        lost = 1 - binary_flux(tt, th)
        der.append([info["e"], info["w_deg"], info["inc"], info["m2"], info["r2"], info["L2"], ph2, mdef,
                    lost.max() * 1e6])
    der = np.array(der)
    q = lambda x: [float(v) for v in np.percentile(x, [2.5, 16, 50, 84, 97.5])]
    out = dict(acceptance=float(np.mean(sampler.acceptance_fraction)), nsteps=nsteps, nwalkers=nwalkers,
               params={n: q(ch[:, i]) for i, n in enumerate(["tc", "cosi", "ecosw", "esinw", "K", "m1", "r1", "sR", "sF"])},
               derived={n: q(der[:, i]) for i, n in enumerate(["e", "w_deg", "inc_deg", "m2", "r2", "L2",
                                                               "other_phase", "other_model_deficit_ppm",
                                                               "dip_depth_smeared_ppm"])})
    try:
        out["tau"] = [float(x) for x in sampler.get_autocorr_time(quiet=True)]
    except Exception:
        pass
    print(json.dumps(out, indent=1))
    (OUT / "kepler1541_mcmc.json").write_text(json.dumps(out, indent=1))
    np.save(OUT / "kepler1541_chain.npy", ch[::10])


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    L = LikeWD()
    fr = json.loads((OUT / "kepler1541_fit.json").read_text())
    thb, thp = np.array(fr["binary"]["theta"]), np.array(fr["planet"]["theta"])
    thw = np.array(fr["white_dwarf"]["circular"]["theta"])
    the = np.array(fr["white_dwarf"]["eccentric"]["theta"])
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw=dict(width_ratios=[1.1, 1]))
    x = (L.t - T0) * 24
    edges = np.arange(-18, 18.01, 1 / 3)
    idx = np.digitize(x, edges)
    keep = [i for i in range(1, len(edges)) if np.any(idx == i)]
    xb = np.array([x[idx == i].mean() for i in keep])
    yb = np.array([np.average(L.f[idx == i], weights=L.e[idx == i] ** -2) for i in keep])
    eb = np.array([np.sum(L.e[idx == i] ** -2) ** -0.5 for i in keep])
    ax[0].errorbar(xb, (yb - 1) * 1e6, eb * 1e6, fmt="o", ms=3, color="k", zorder=1,
                   label="Kepler Q1-Q17, folded, 20-min bins")
    tm = T0 + np.linspace(-0.75, 0.75, 1501)
    fb = fr["binary"]; fw = fr["white_dwarf"]["circular"]; fp = fr["planet"]
    ax[0].plot((tm - T0) * 24, (binary_flux(tm, thb) - 1) * 1e6, "C3", lw=1.5,
               label=f"M dwarf grazed by the K star ($\\chi^2$ {fb['chi2_dip']:.0f})")
    ax[0].plot((tm - T0) * 24, (wd_flux(tm, thw) - 1) * 1e6, "C0", lw=2,
               label=f"white dwarf occulted by the K star ($\\chi^2$ {fw['chi2_dip']:.0f})")
    ax[0].plot((tm - T0) * 24, (planet_flux(tm, thp) - 1) * 1e6, "C1--", lw=1.2,
               label=f"planet transit ($\\chi^2$ {fp['chi2_dip']:.0f})")
    ax[0].set_xlim(-6, 6)
    ax[0].set_xlabel("hours from the dip (Kepler epoch)")
    ax[0].set_ylabel("flux - 1 (ppm)")
    ax[0].set_title(f"the dip: {fp['n_bins'] if 'n_bins' in fp else len(L.t)} 5-min bins, flat line $\\chi^2$ "
                    f"{fr['chi2_flat']:.0f}", fontsize=9)
    ax[0].legend(fontsize=7.5, loc="lower left")
    ax[1].errorbar(L.ophi, -L.odep, L.oerr, fmt="o", ms=3, color="k", label="Kepler, mean in 1.5 h (errors x1.5)")
    fine = np.linspace(0.2, 0.8, 601)
    ax[1].plot(fine, -L.other_model(thw, fine), "C0", lw=2,
               label=f"WD, circular: M$_2$ {fw['derived']['m2']:.2f}, transit + self-lensing")
    for m2, col in ((0.40, "C2"), (0.65, "C4")):
        th = thw.copy()
        th[4] = th[4] * ((m2 / fw['derived']['m2']) * ((th[5] + fw['derived']['m2']) / (th[5] + m2)) ** (2 / 3))
        _, inf = wd_flux(np.array([T0]), th, full=True)
        ax[1].plot(fine, -L.other_model(th, fine), color=col, lw=1, ls="--",
                   label=f"same, M$_2$ {inf['m2']:.2f} (K {th[4]:.0f} km/s)")
    ax[1].plot(fine, -L.other_model(the, fine), "C0:", lw=1.5,
               label=f"WD, eccentric (e {fr['white_dwarf']['eccentric']['derived']['e']:.2f}): misses the disc")
    ax[1].set_xlabel("orbital phase after the dip")
    ax[1].set_ylabel("flux - 1 (ppm)")
    ax[1].set_xlim(0.3, 0.7)
    ax[1].set_title("other conjunction (WD in front of the K star)", fontsize=9)
    ax[1].legend(fontsize=7, loc="lower left")
    fig.suptitle("Kepler-1541 (KIC 10714072) = K dwarf + white dwarf?  P = 8.4069 d; "
                 "models integrated over the 29.4-min cadence", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "kepler1541_model.png", dpi=130)
    print("wrote kepler1541_model.png")


# ---------- white-dwarf model ----------
C_LIGHT = 2.99792458e8


def wd_radius(m):
    """Zero-temperature WD radius (Rsun), Eggleton's formula (Verbunt & Rappaport 1988)."""
    mch, mp = 1.44, 0.00057
    return (0.0114 * np.sqrt((m / mch) ** (-2 / 3) - (m / mch) ** (2 / 3))
            * (1 + 3.5 * (m / mp) ** (-2 / 3) + mp / m) ** (-2 / 3))


def wd_teff(L, r2, r1):
    """WD Teff from the Kepler-band flux ratio L = (r2/r1)^2 * sb_ratio(T)."""
    target = L / (r2 / r1) ** 2
    grid = np.linspace(2500, 20000, 400)
    vals = np.array([sb_ratio(T) for T in grid])
    return float(np.interp(target, vals, grid, left=np.nan, right=np.nan))


WD_NAMES = ["tc", "cosi", "ecosw", "esinw", "K", "m1", "r1", "sR", "L2"]


def wd_flux(t, theta, full=False, nsub=NSUB):
    """K star + white dwarf: occultation of the WD at the dip; at the other conjunction the WD transits the
    K star and lenses it (excess = 2 pi R_E^2 times the local intensity, R_E^2 = 4 G M2 |z| / c^2, valid for
    R_E << R1: modelled as a disc of radius sqrt(2) R_E of negative opacity)."""
    tc, cosi, ecw, esw, K, m1, r1, sR, L2 = theta
    e = np.hypot(ecw, esw)
    w = np.arctan2(esw, ecw)
    inc = np.arccos(cosi)
    m2 = m2_from_k(K, m1, np.sin(inc), e)
    r2 = sR * wd_radius(m2)
    a = ((G * (m1 + m2) * MSUN * (P * DAY) ** 2) / (4 * np.pi ** 2)) ** (1 / 3) / RSUN
    off = (np.arange(nsub) - (nsub - 1) / 2) / nsub * CAD if nsub > 1 else np.zeros(1)
    tt = (t[:, None] + off[None, :]).ravel()
    d, z = sky_sep(tt, tc, a, e, w, inc)
    lost = np.zeros_like(tt)
    beh = z < 0
    # occultation of the WD (uniform disc; ingress ~1 min, so its limb darkening is irrelevant)
    lost[beh] = L2 * covered_fraction(d[beh], r1, r2, (0.0, 0.0))
    fr = ~beh
    if fr.any():
        rE = np.sqrt(4 * G * m2 * MSUN * np.abs(z[fr]) * RSUN / C_LIGHT ** 2) / RSUN
        occ = covered_fraction(d[fr], r2, r1, U1)
        lens = np.array([covered_fraction(np.array([dd]), np.sqrt(2) * re, r1, U1)[0] for dd, re in
                         zip(d[fr], rE)]) if fr.sum() < 50 else _lens_vec(d[fr], rE, r1)
        lost[fr] = occ - lens
    flux = ((1 + L2 - lost) / (1 + L2)).reshape(len(t), len(off)).mean(axis=1)
    if full:
        rE0 = np.sqrt(4 * G * m2 * MSUN * a * RSUN / C_LIGHT ** 2) / RSUN
        return flux, dict(e=e, w_deg=np.degrees(w) % 360, inc=np.degrees(inc), m2=m2, r2=r2, a=a, rE=rE0,
                          teff2=wd_teff(L2, r2, r1), b_dip=a * cosi / r1)
    return flux


def _lens_vec(d, rE, r1):
    """covered_fraction with a different occulter radius per point (R_E varies slowly with z)."""
    out = np.zeros_like(d)
    rr = (np.arange(NR) + 0.5) / NR
    mu = np.sqrt(1 - rr ** 2)
    I = 1 - U1[0] * (1 - mu) - U1[1] * (1 - mu) ** 2
    wgt = I * 2 * rr / NR
    norm = wgt.sum()
    ro = (np.sqrt(2) * rE / r1)[:, None]
    hit = d / r1 < ro[:, 0] + 1
    if not hit.any():
        return out
    dd = (d / r1)[hit][:, None]
    ro = ro[hit]
    r = rr[None, :]
    cosang = (r ** 2 + dd ** 2 - ro ** 2) / (2 * r * dd + 1e-30)
    frac = np.where(cosang <= -1, 1.0, np.where(cosang >= 1, 0.0, np.arccos(np.clip(cosang, -1, 1)) / np.pi))
    frac = np.where(dd + r <= ro, 1.0, frac)
    out[hit] = (frac * wgt).sum(axis=1) / norm
    return out


def lnprior_wd(th):
    tc, cosi, ecw, esw, K, m1, r1, sR, L2 = th
    if not (0 <= cosi < 0.1 and np.hypot(ecw, esw) < 0.6 and 10 < K < 80 and 0.6 < m1 < 1.2 and 0.6 < r1 < 1.1
            and 0.8 < sR < 1.4 and 0 < L2 < 2e-3 and abs(tc - T0) < 0.05):
        return -np.inf
    return -0.5 * (((ecw - ECW_P) / EC_ERR) ** 2 + ((esw - ESW_P) / EC_ERR) ** 2 + ((K - K_OBS) / K_ERR) ** 2
                   + ((m1 - 0.886) / 0.05) ** 2 + ((r1 - 0.811) / 0.04) ** 2 + ((sR - 1.05) / 0.08) ** 2)


class LikeWD(Like):
    """Dip bins + the measured deficit over phases 0.2-0.8 (every 4th point of the table, ~1.6 h apart; errors
    inflated by 1.5 for the red noise seen in the table)."""
    def __init__(self, circular=False):
        super().__init__()
        self.circular = circular
        k = slice(0, None, 4)
        self.ophi, self.odep, self.oerr = self.phi[k], self.dep[k], self.err[k] * 1.5

    def other_model(self, th, phis=None):
        phis = self.ophi if phis is None else phis
        tt = th[0] + phis[:, None] * P + self.win[None, :]
        fl = wd_flux(tt.ravel(), th, nsub=3).reshape(tt.shape)
        return (1 - fl.mean(axis=1)) * 1e6

    def wd(self, th):
        if self.circular:
            th = np.array(th, float); th[2] = th[3] = 0.0
        lp = lnprior_wd(th) if not self.circular else lnprior_wd(np.r_[th[:2], ECW_P, ESW_P, th[4:]])
        if not np.isfinite(lp):
            return -np.inf
        c2 = chi2(wd_flux(self.t, th), self.f, self.e)
        c2o = float(np.sum(((self.other_model(th) - self.odep) / self.oerr) ** 2))
        return lp - 0.5 * (c2 + c2o)


def fit_wd():
    from scipy.optimize import minimize
    res = {}
    for circ in (False, True):
        L = LikeWD(circular=circ)
        base = chi2(np.ones_like(L.f), L.f, L.e)
        base_o = float(np.sum((L.odep / L.oerr) ** 2))
        nlp = lambda th: -L.wd(th) if np.isfinite(L.wd(th)) else 1e30
        starts = []
        for cosi in np.linspace(0.005, 0.045, 9):
            for esw in ((0.0,) if circ else (-0.2, -0.1, 0.0, 0.1)):
                for K in (39.2, 45.0):
                    th0 = np.array([T0, cosi, 0.0 if circ else ECW_P, esw, K, 0.886, 0.811, 1.05, 1.6e-4])
                    starts.append((nlp(th0), th0))
        starts.sort(key=lambda x: x[0])
        best = None
        for _, th0 in starts[:4]:
            r = minimize(nlp, th0, method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-8,
                                                                       fatol=1e-4, adaptive=True))
            if best is None or r.fun < best.fun:
                best = r
        th = best.x.copy()
        if circ:
            th[2] = th[3] = 0.0
        _, info = wd_flux(np.array([T0]), th, full=True)
        c2 = chi2(wd_flux(L.t, th), L.f, L.e)
        om = L.other_model(th)
        c2o = float(np.sum(((om - L.odep) / L.oerr) ** 2))
        fine = np.linspace(0.2, 0.8, 601)
        omf = L.other_model(th, fine)
        res["circular" if circ else "eccentric"] = dict(
            theta=list(th), names=WD_NAMES, derived={k: float(v) for k, v in info.items()},
            chi2_dip=c2, chi2_dip_flat=base, chi2_other=c2o, chi2_other_flat=base_o, n_other=len(L.ophi),
            other_model_extreme_ppm=float(omf[np.argmax(np.abs(omf))]),
            other_model_extreme_phase=float(fine[np.argmax(np.abs(omf))]),
            lnprior=float(lnprior_wd(th)))
        print(json.dumps(res["circular" if circ else "eccentric"], indent=1))
    fr = json.loads((OUT / "kepler1541_fit.json").read_text())
    fr["white_dwarf"] = res
    (OUT / "kepler1541_fit.json").write_text(json.dumps(fr, indent=1, default=float))


def mcmc_wd(nsteps=3000, nwalkers=32):
    import emcee
    L = LikeWD()
    best = np.array(json.loads((OUT / "kepler1541_fit.json").read_text())["white_dwarf"]["eccentric"]["theta"])
    scale = np.array([3e-4, 2e-3, 0.02, 0.02, 2, 0.02, 0.02, 0.03, 1e-5])
    rng = np.random.default_rng(2)
    p0 = []
    while len(p0) < nwalkers:
        th = best + scale * rng.normal(size=9) * 0.3
        if np.isfinite(L.wd(th)):
            p0.append(th)
    sampler = emcee.EnsembleSampler(nwalkers, 9, L.wd)
    sampler.run_mcmc(np.array(p0), nsteps, progress=False)
    ch = sampler.get_chain(discard=nsteps // 2, flat=True)
    der = []
    for th in ch[:: max(1, len(ch) // 2000)]:
        _, info = wd_flux(np.array([T0]), th, full=True)
        der.append([info[k] for k in ("e", "w_deg", "inc", "m2", "r2", "teff2", "b_dip")])
    der = np.array(der)
    q = lambda x: [float(v) for v in np.nanpercentile(x, [2.5, 16, 50, 84, 97.5])]
    out = dict(acceptance=float(np.mean(sampler.acceptance_fraction)), nsteps=nsteps, nwalkers=nwalkers,
               params={n: q(ch[:, i]) for i, n in enumerate(WD_NAMES)},
               derived={n: q(der[:, i]) for i, n in enumerate(["e", "w_deg", "inc_deg", "m2", "r2", "teff2", "b_dip"])})
    try:
        out["tau"] = [float(x) for x in sampler.get_autocorr_time(quiet=True)]
    except Exception:
        pass
    print(json.dumps(out, indent=1))
    (OUT / "kepler1541_mcmc_wd.json").write_text(json.dumps(out, indent=1))
    np.save(OUT / "kepler1541_chain_wd.npy", ch[::10])


if __name__ == "__main__":
    {"fit": fit, "mcmc": mcmc, "plot": plot, "fit_wd": fit_wd, "mcmc_wd": mcmc_wd}[sys.argv[1]]()
