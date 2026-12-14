"""Bondi-nugget hypothesis, part 8: molecular clouds are discrete. How much do nugget masses scatter between stars?

Molecular clouds give most of the accreted mass (script 40), but a star meets only a finite number of them, so the
nugget mass is random. If most stars meet few clouds, the median nugget can be far lighter than the mean of the
filling-factor treatment (scripts 40-47), and the Gaia limit must use the whole distribution.

Cloud population (order of magnitude, local Milky Way):
 * mass function dN/dM ~ M^-1.7, 1e2-1e6 Msun (Heyer & Dame 2015); size from a constant surface density,
   M = pi R^2 Sigma_cl, Sigma_cl = 100 Msun/pc^2; internal turbulence sigma_t = 0.7 (R/pc)^0.5 km/s (Larson);
 * number density normalised to the MC phase of script 40: volume-weighted mean n_H = 300 cm^-3 x ff 0.002 = 0.6 cm^-3
   in the midplane (mean molecular mass per H 1.4 m_H);
 * each crossing at impact parameter b accretes Mdot_BHL(n_cl, u, c_eff) x chord / u, chord = 2 sqrt(R^2 - b^2).
Every other phase is treated as smooth (many encounters), with the vertical weights of script 47.
Kinematics: the isothermal populations of script 47 (sigma_z), one relative speed u drawn per star (conservative: no
averaging of u along the orbit). H II feedback is left out here (it changes the disk masses by <= 0.1 dex at u >= 30).
For each star: number of crossings per cloud-mass bin from Poisson(path x n_cl x pi R^2), path = u tau w_MC.
Gaia: f_max for each star's nugget (saturation with the conduction floor incl. electrons, script 44) and the population
limit f_pop = 1 / < 1/f_max,i > (exact when all stars fall in the same CMD box, approximate otherwise).
Single-threaded, low priority. Outputs: data/cloud_stochastic.csv, data/cloud_stochastic.log, figures/cloud_stochastic.png
"""
import importlib
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, "scripts")
import counts  # noqa: E402

em = importlib.import_module("41_bondi_emulator")
sat = importlib.import_module("44_saturation")
b40 = importlib.import_module("40_bondi_nuggets")
dd = importlib.import_module("47_dark_disk")

PC, MSUN_G, MH, YR = 3.0857e18, 1.989e33, 1.6726e-24, 3.156e7
SIG_CL = 100.0
NSTAR = 4000
TAU = 10.0
rng = np.random.default_rng(7)


def cloud_bins():
    lm = np.linspace(2, 6, 41)
    m = 10 ** (0.5 * (lm[1:] + lm[:-1]))
    dn = m ** -1.7 * np.diff(10**lm)                  # relative numbers per bin
    R = np.sqrt(m / (np.pi * SIG_CL))                  # pc
    n_cl = m * MSUN_G / (1.4 * MH) / (4 / 3 * np.pi * (R * PC) ** 3)   # cm^-3
    vol = 4 / 3 * np.pi * (R * PC) ** 3
    # normalise: sum N_i vol_i n_cl_i = 0.6 cm^-3 (per cm^3 of midplane)
    norm = 0.6 / np.sum(dn * vol * n_cl)
    N = dn * norm                                      # clouds per cm^3 in the midplane
    sig_t = 0.7 * np.sqrt(R) * 1e5
    return m, R * PC, n_cl, N, sig_t


def smooth_rate(u, wph):
    """g/s from the non-MC phases (BHL for fluids, ballistic for WNM), vertical weights wph, speed u [km/s]."""
    tot = 0.0
    for ph, (n, Tg, ff, mu, fluid) in b40.PHASES.items():
        if ph == "MC":
            continue
        r = b40.mdot_bhl(1.0, n, Tg, mu, u) if fluid else b40.mdot_ballistic(1.0, n, u)
        tot += wph[ph] * ff * r
    return tot


def masses(sz, n=NSTAR):
    wph, _ = dd.weights(sz)
    sR, sp = 1.6 * sz, 1.2 * sz
    va = min(sR**2 / 80.0, 220.0)
    u = np.sqrt(rng.normal(0, sR, n) ** 2 + (rng.normal(0, sp, n) - va) ** 2 + rng.normal(0, sz, n) ** 2)
    u = np.maximum(u, 1.0)
    m, R, n_cl, N, sig_t = cloud_bins()
    t = TAU * 1e9 * YR
    M_smooth = np.array([smooth_rate(x, wph) for x in u]) * t
    M_mc = np.zeros(n)
    mean_mc = np.zeros(n)
    ncross = np.zeros(n)
    for i in range(n):
        path = u[i] * 1e5 * t * wph["MC"]
        lam = path * N * np.pi * R**2                  # expected crossings per bin
        k = rng.poisson(lam)
        ncross[i] = k.sum()
        v = np.sqrt((u[i] * 1e5) ** 2 + (0.19e5) ** 2 + sig_t**2)   # c_s(15 K, mu 2.3) = 0.23 km/s; turbulence
        mdot = 4 * np.pi * (6.674e-8 * MSUN_G) ** 2 * 1.4 * n_cl * MH / v**3
        acc = 0.0
        for j in np.nonzero(k)[0]:
            b2 = rng.random(k[j])
            acc += np.sum(mdot[j] * 2 * R[j] * np.sqrt(1 - b2) / (u[i] * 1e5))
        M_mc[i] = acc
        mean_mc[i] = np.sum(lam * mdot * (4 / 3) * R / (u[i] * 1e5))
    return u, M_smooth, M_mc, mean_mc, ncross


def fgrid(c, dcorr, rho, eps, lms):
    out = []
    for lm in lms:
        Lh = 0.45 * eps**2 * rho * sat.XH * (10**lm / 1e3) / sat.MH_KG / (sat.LSUN / 1e7)
        L = sat.L_floor(c, lm, Lh, rho, dcorr, electrons=True)
        if L < 1e-11:
            out.append(np.inf)
            continue
        T, Rr = sat.TR(c, lm, L, rho, dcorr)
        MG, BR = em._bb(T, Rr / 100)
        out.append(counts.f_max(MG, BR)[0])
    return np.array(out)


def main():
    em._bb = em._load_bb()
    c, _ = em.fit_emulator()
    dcorr = sat.correction()
    lms = np.arange(18.0, 29.01, 0.25)
    rows, dist = [], []
    for sz in [15, 30, 60, 130]:
        u, Ms, Mmc, Mmean, nc = masses(sz)
        M = Ms + Mmc
        lM = np.log10(M)
        lmean_ff = np.log10(np.mean(Ms + Mmean))
        q = np.percentile(lM, [5, 16, 50, 84, 95])
        frac_mc = np.median(Mmc / M)
        print(f"sigma_z {sz:4d}: crossings median {np.median(nc):.0f} (5-95%: {np.percentile(nc, 5):.0f}-"
              f"{np.percentile(nc, 95):.0f}); lg M percentiles 5/16/50/84/95 = " + " ".join(f"{x:.2f}" for x in q)
              + f"; lg <M> = {np.log10(M.mean()):.2f}; filling-factor mean {lmean_ff:.2f}; median MC share {frac_mc:.2f}",
              flush=True)
        dist.append(pd.DataFrame(dict(sigma_z=sz, u=u, logM=lM, logM_smooth=np.log10(Ms), n_cross=nc)))
        for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
            for eps in np.logspace(-14, -10, 9):
                fg = fgrid(c, dcorr, rho, eps, lms)
                lf = np.interp(lM, lms, np.log10(np.clip(fg, 1e-12, 1e30)))
                f_pop = 1 / np.mean(10 ** (-lf))
                f_med = float(np.interp(np.median(lM), lms, fg))
                f_mean = float(np.interp(np.log10(M.mean()), lms, fg))
                rows.append(dict(sigma_z=sz, rho_core=rho, eps=eps, f_pop=f_pop, f_at_median=f_med, f_at_mean=f_mean))
    D = pd.DataFrame(rows)
    D.to_csv("data/cloud_stochastic.csv", index=False)
    pd.concat(dist).to_csv("data/cloud_stochastic_masses.csv", index=False)
    return D, pd.concat(dist)


def summary(D):
    pd.set_option("display.width", 250)
    print("\npopulation limit f_pop (stochastic) vs. f at the mean mass (filling-factor treatment):")
    for sz, g in D.groupby("sigma_z"):
        print(f"\nsigma_z = {sz} km/s")
        t = g.assign(txt=[f"{a:.1e} / {b:.1e}" for a, b in zip(g.f_pop, g.f_at_mean)])
        print(t.pivot(index="eps", columns="rho_core", values="txt").to_string())
    print("\nsmallest eps with f_pop < 1 for all larger eps:")
    out = {}
    for (sz, rho), g in D.groupby(["sigma_z", "rho_core"]):
        g = g.sort_values("eps")
        ok = (g.f_pop < 1).values
        i = len(ok)
        while i > 0 and ok[i - 1]:
            i -= 1
        out[(sz, rho)] = f"{g.eps.values[i]:.0e}" if i < len(ok) else "none"
    print(pd.Series(out).unstack().to_string())


def plot(M):
    fig, ax = plt.subplots(figsize=(8, 5))
    for sz, g in M.groupby("sigma_z"):
        ax.hist(g.logM, bins=60, histtype="step", density=True, label=f"σ_z = {sz} km/s")
    ax.set_xlabel("lg nugget mass after 10 Gyr [g]"); ax.set_ylabel("fraction of stars"); ax.legend()
    ax.set_title("Nugget masses with discrete molecular-cloud encounters (1 M☉ mirror star)")
    plt.tight_layout(); plt.savefig("figures/cloud_stochastic.png", dpi=120)
    print("saved figures/cloud_stochastic.png")


if __name__ == "__main__":
    D, M = main()
    summary(D)
    plot(M)
