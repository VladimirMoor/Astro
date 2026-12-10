"""Rough Gaia DR4 companion limits from a clean 5-parameter solution (RUWE ~ 0.96, no NSS solution).

Model: N_fov field-of-view transits spread over the DR4 baseline (2014.57-2020.08), random scan angles,
one AL measurement per transit with error sigma_fov, calibrated so that the simulated parallax error
equals the published one. A companion on a circular orbit (random orientation and phase) moves the
photocentre by alpha = a * q / (1 + q) / d (dark companion). The 5-parameter fit absorbs what it can;
a companion is 'excluded' when the expected UWE of the residuals exceeds a threshold (1.4: the usual
non-single-star cut; 1.25: tighter). Fraction of random orientations above the threshold is reported.
"""
import numpy as np

rng = np.random.default_rng(1)
MJUP = 9.546e-4  # M_sun


def design(t, theta, ra, dec):
    # Earth barycentric position, circular orbit, ecliptic -> equatorial (approximation)
    lam = 2 * np.pi * (t - 0.22) + np.pi  # sun longitude 0 at ~March equinox -> Earth opposite
    eps = np.radians(23.44)
    X, Y, Z = np.cos(lam), np.sin(lam) * np.cos(eps), np.sin(lam) * np.sin(eps)
    a, d = np.radians(ra), np.radians(dec)
    pa = X * np.sin(a) - Y * np.cos(a)                              # parallax factor in ra*
    pd_ = X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d)
    s, c = np.sin(theta), np.cos(theta)
    tt = t - 2017.5
    return np.column_stack([s, c, pa * s + pd_ * c, tt * s, tt * c])


def run(name, ra, dec, plx, plx_err, n_fov, mstar, periods_d, masses_mj, ntrial=200):
    t = np.sort(rng.uniform(2014.57, 2020.08, n_fov))
    theta = rng.uniform(0, 2 * np.pi, n_fov)
    A = design(t, theta, ra, dec)
    cov = np.linalg.inv(A.T @ A)
    sigma = plx_err / np.sqrt(cov[2, 2])                           # sigma_fov per transit
    P = np.eye(n_fov) - A @ cov @ A.T                               # residual projector
    print(f"\n{name}: d = {1000/plx:.0f} pc, M = {mstar} Msun, N_fov = {n_fov}, sigma_fov = {sigma*1000:.0f} uas")
    print("P [d]   " + " ".join(f"{m:>7.0f}MJ" for m in masses_mj) + "   (fraction with UWE > 1.4 / 1.25)")
    for Pd in periods_d:
        row = []
        for mj in masses_mj:
            m2 = mj * MJUP
            a_au = ((mstar + m2) * (Pd / 365.25) ** 2) ** (1 / 3)
            alpha = a_au * m2 / (mstar + m2) * plx                  # mas
            hit14 = hit125 = 0
            for _ in range(ntrial):
                ph = rng.uniform(0, 2 * np.pi); inc = np.arccos(rng.uniform(-1, 1)); Om = rng.uniform(0, 2 * np.pi)
                u = 2 * np.pi * (t - 2017.5) * 365.25 / Pd + ph
                x, y = np.cos(u), np.sin(u) * np.cos(inc)           # orbit plane -> sky
                dra = alpha * (x * np.cos(Om) - y * np.sin(Om))
                ddec = alpha * (x * np.sin(Om) + y * np.cos(Om))
                sig = dra * np.sin(theta) + ddec * np.cos(theta)
                r = P @ sig
                uwe = np.sqrt(1 + (r @ r) / (sigma ** 2 * (n_fov - 5)))
                hit14 += uwe > 1.4; hit125 += uwe > 1.25
            row.append(f"{hit14/ntrial:4.2f}/{hit125/ntrial:4.2f}")
        print(f"{Pd:6.0f}  " + " ".join(f"{s:>9}" for s in row))


masses = [1, 3, 10, 30, 80, 200]
periods = [300, 550, 1000, 2000, 4000, 8000]
run("KIC 10556420", 299.0539, 47.7430, 5.3727, 0.00542, 78, 0.95, periods, masses)
run("KIC 9775416", 293.8686, 46.5066, 1.8003, 0.00562, 83, 1.1, periods, masses)
