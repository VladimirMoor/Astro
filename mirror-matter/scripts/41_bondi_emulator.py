"""Bondi-nugget hypothesis, part 2: predicted Gaia photometry for BHL nugget masses beyond the Cabral+2026 grid.

Script 40 found that BHL masses (1e22-1e28 g) mostly fall outside the published optically thick grid (which keeps
L_nug < L_sun). Here:
 1. Emulator: log T_eff of a thick nugget as a polynomial (deg 2) in (log M, log L, log rho_core), fitted to the
    Cabral+2026 grid (rho_core 1e-5 - 100). Checked by training on all but the top 2 dex of mass per rho_core and
    predicting the top (extrapolation test). R follows from L = 4 pi R^2 sigma T^4; Gaia M_G, BP-RP from a blackbody
    (as in script 23).
 2. Luminosity: L_heat = xi (rho_core/rho_sun) X M / m_H [W] (Cabral+2026 physics.L_heating), capped at
    L_cap = L_sun (1 M_sun mirror star): above it the nugget would drain more power than the mirror star produces and
    the unperturbed-star assumption fails ("saturated" regime; also run with L_cap = 0.1 L_sun).
 3. Masses: BHL + ballistic (script 40 accretion table), disk (u = 30 km/s) and halo (u = 250 km/s, 5% duty) kinematics,
    ages 1 and 10 Gyr, accretion efficiency eta = 1 and 0.1; the published capture estimates for comparison.
 4. f limits from Gaia DR4 100 pc (counts.f_max, completeness-corrected, M_MS = 1 M_sun).
Outputs: data/bondi_emulator.csv, figures/bondi_emulator.png, data/bondi_emulator.log
"""
import importlib
import itertools
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "scripts")
import counts  # noqa: E402

SIG, LSUN, MH_KG, XH, YR = 5.670374419e-8, 3.828e26, 1.6735575e-27, 0.70, 3.156e7


def _load_bb():
    import glob
    name = [p for p in glob.glob("scripts/23_*.py")][0].split("/")[-1][:-3]
    return importlib.import_module(name).bb_mags


_bb = None


def feats(lm, ll, lr, deg=2):
    X = np.c_[np.atleast_1d(lm) - 24, np.atleast_1d(ll) + 3, np.atleast_1d(lr)]
    cols = [np.ones(len(X))]
    for d in range(1, deg + 1):
        for c in itertools.combinations_with_replacement(range(3), d):
            cols.append(np.prod(X[:, c], axis=1))
    return np.column_stack(cols)


def fit_emulator():
    t = pd.read_csv("data/models/thick/thick_photometry.csv")
    t = t[t.rho_core <= 100].reset_index(drop=True)
    lm, ll, lr, y = t.logM_g.values, t.logL.values, np.log10(t.rho_core.values), np.log10(t["T"].values)
    A = feats(lm, ll, lr)
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    tr = lm < t.groupby("rho_core").logM_g.transform("max").values - 2
    c2 = np.linalg.lstsq(A[tr], y[tr], rcond=None)[0]
    r, r2 = y - A @ c, y[~tr] - A[~tr] @ c2
    # photometric effect of the extrapolation error
    T_true, R_true = t["T"].values[~tr], t.R_m.values[~tr]
    T_pred = 10 ** (A[~tr] @ c2)
    R_pred = np.sqrt(10 ** ll[~tr] * LSUN / (4 * np.pi * SIG * T_pred**4))
    m_true = np.array([_bb(a, b) for a, b in zip(T_true, R_true)])
    m_pred = np.array([_bb(a, b) for a, b in zip(T_pred, R_pred)])
    d = m_pred - m_true
    print(f"emulator log T: fit rms {r.std():.3f} (max {abs(r).max():.3f}); extrapolation by 2 dex in M: "
          f"rms {r2.std():.3f} (max {abs(r2).max():.3f}), n = {(~tr).sum()}")
    print(f"  -> photometric error of extrapolation: dM_G rms {d[:, 0].std():.2f} (max {abs(d[:, 0]).max():.2f}), "
          f"dBP-RP rms {d[:, 1].std():.2f} (max {abs(d[:, 1]).max():.2f})")
    lin = np.linalg.lstsq(np.c_[np.ones(len(lm)), lm, ll, lr], y, rcond=None)[0]
    print(f"  linear approx: T ~ M^{lin[1]:.3f} L^{lin[2]:.3f} rho_core^{lin[3]:.3f}")
    return c, (lm.min(), lm.max())


def predict(c, logM, logL, rho):
    T = 10 ** (feats(logM, logL, np.log10(rho)) @ c)[0]
    R = np.sqrt(10**logL * LSUN / (4 * np.pi * SIG * T**4))
    MG, BR = _bb(T, R)
    return T, R, MG, BR


def masses():
    A = pd.read_csv("data/bondi_mass.csv")
    A = A[(A.phase == "TOTAL") & (A.m_ms == 1.0)].set_index("kin")
    out = []
    for kin in ["disk", "halo"]:
        b, bl = A.loc[kin, "M_per_Gyr_bhl"], A.loc[kin, "M_per_Gyr_ballistic"]
        for eta in [1.0, 0.1]:
            out.append((f"{kin} BHL eta={eta}", kin, lambda tau, rho, b=b, bl=bl, eta=eta: (eta * b + bl) * tau))
        out.append((f"{kin} ballistic (Cabral+2026)", kin, lambda tau, rho, bl=bl: bl * tau))
    out.append(("geometric (Armstrong+2023)", "-", lambda tau, rho: 1e16 / rho * tau))
    return out


def run(c):
    rows = []
    eps_grid = np.logspace(-14, -8, 25)
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        for tau in [1.0, 10.0]:
            for name, kin, mfun in masses():
                M = mfun(tau, rho)
                for Lcap in [1.0, 0.1]:
                    for eps in eps_grid:
                        xi = 0.45 * eps**2
                        Lh = xi * rho * XH * (M / 1e3) / MH_KG / LSUN
                        L = min(Lh, Lcap)
                        if L < 1e-11 or M < 1e18:   # below the thick grid / thin regime: not emulated
                            continue
                        T, R, MG, BR = predict(c, np.log10(M), np.log10(L), rho)
                        f, n = counts.f_max(MG, BR)
                        rows.append(dict(rho_core=rho, tau=tau, scenario=name, kin=kin, logM=np.log10(M), L_cap=Lcap,
                                         eps=eps, logL=np.log10(L), saturated=Lh > Lcap, T=T, R_Rsun=R / 6.957e8,
                                         MG=MG, BR=BR, f_max=f, n_obs=n))
    R = pd.DataFrame(rows)
    R.to_csv("data/bondi_emulator.csv", index=False)
    return R


def summary(R):
    g0 = R[R.L_cap == 1.0]
    for (rho, tau, sc), g in g0.groupby(["rho_core", "tau", "scenario"], sort=False):
        c1, c2 = g[g.f_max < 1], g[g.f_max < 0.01]
        sat = g[g.saturated]
        s = f"f<1: eps {c1.eps.min():.0e}-{c1.eps.max():.0e}" if len(c1) else "f<1: nowhere"
        s += f"; f<1%: {c2.eps.min():.0e}-{c2.eps.max():.0e}" if len(c2) else "; f<1%: nowhere"
        if len(sat):
            s += (f" | saturated from eps {sat.eps.min():.0e}: T {sat['T'].iloc[0]:.0f} K, R {sat.R_Rsun.iloc[0]:.3f} Rsun,"
                  f" M_G {sat.MG.iloc[0]:.1f}, BP-RP {sat.BR.iloc[0]:.2f}, f<{sat.f_max.iloc[0]:.1e}")
        print(f"rho={rho:6} tau={tau:4} {sc:30s} lgM={g.logM.iloc[0]:5.1f}: {s}")
    print("\nsaturated regime with L_cap = 0.1 L_sun (rho, tau, scenario -> M_G, BP-RP, f_max):")
    s = R[(R.L_cap == 0.1) & R.saturated].groupby(["rho_core", "tau", "scenario"], sort=False).first()
    print(s[["logM", "T", "R_Rsun", "MG", "BR", "f_max"]].round(3).to_string())


def plot(R):
    fig, axes = plt.subplots(2, 3, figsize=(17, 9))
    cols = {"geometric (Armstrong+2023)": "grey", "disk ballistic (Cabral+2026)": "tab:blue",
            "disk BHL eta=1.0": "tab:red", "disk BHL eta=0.1": "tab:orange",
            "halo ballistic (Cabral+2026)": "tab:cyan", "halo BHL eta=1.0": "tab:purple", "halo BHL eta=0.1": "violet"}
    for ax, rho in zip(axes.flat, [0.01, 0.1, 1.0, 10.0, 100.0]):
        for sc, col in cols.items():
            g = R[(R.rho_core == rho) & (R.tau == 10.0) & (R.scenario == sc) & (R.L_cap == 1.0)].sort_values("eps")
            if len(g):
                ax.plot(g.eps, np.clip(g.f_max, 1e-6, 1e6), "-", color=col, label=f"{sc} (lgM {g.logM.iloc[0]:.1f})")
                s = g[g.saturated]
                ax.plot(s.eps, np.clip(s.f_max, 1e-6, 1e6), "o", ms=3, color=col)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.axhline(1, color="k", ls=":")
        ax.set_ylim(1e-6, 1e6); ax.set_xlabel("ε"); ax.set_title(f"ρ_core = {rho} ρ☉, 10 Gyr")
        ax.legend(fontsize=6.5)
    axes[0, 0].set_ylabel("95% upper limit on f"); axes[1, 0].set_ylabel("95% upper limit on f")
    ax = axes[1, 2]
    s = R[(R.saturated) & (R.L_cap == 1.0)].drop_duplicates(["rho_core", "tau", "scenario"])
    sc = ax.scatter(s.BR, s.MG, c=np.log10(s.rho_core), cmap="viridis", s=25)
    ax.invert_yaxis(); ax.set_xlabel("BP-RP"); ax.set_ylabel("M_G")
    ax.set_title("saturated nuggets (L = L☉): Gaia CMD position"); plt.colorbar(sc, ax=ax, label="log ρ_core/ρ☉")
    plt.suptitle("Bondi-nugget hypothesis: limits with emulated thick-nugget photometry (dots: saturated, L_nug = L☉)")
    plt.tight_layout(); plt.savefig("figures/bondi_emulator.png", dpi=120)
    print("saved figures/bondi_emulator.png")


if __name__ == "__main__":
    _bb = _load_bb()
    c, _ = fit_emulator()
    R = run(c)
    summary(R)
    plot(R)


def margin(c):
    """How much may accretion be suppressed (relative to disk BHL, eta = 1, 10 Gyr) and the model still be excluded?
    For each (rho_core, eps): the smallest nugget mass M_min such that f_max < 1 (and < 0.01) for every M between
    M_min and M_BHL. Masses restricted to the range covered by the thick grid's lower end (no thin-regime emulation)."""
    A = pd.read_csv("data/bondi_mass.csv")
    A = A[(A.phase == "TOTAL") & (A.m_ms == 1.0) & (A.kin == "disk")].iloc[0]
    M_bhl = (A.M_per_Gyr_bhl + A.M_per_Gyr_ballistic) * 10
    t = pd.read_csv("data/models/thick/thick_photometry.csv")
    rows = []
    for rho in [0.01, 0.1, 1.0, 10.0, 100.0]:
        lm_lo = t[np.isclose(t.rho_core, rho)].logM_g.min()
        lms = np.arange(np.log10(M_bhl), lm_lo - 1e-9, -0.1)
        for eps in np.logspace(-14, -8, 13):
            xi = 0.45 * eps**2
            res = {}
            for thr in [1.0, 0.01]:
                last = np.nan
                for lm in lms:
                    Lh = xi * rho * XH * (10**lm / 1e3) / MH_KG / LSUN
                    L = min(Lh, 1.0)
                    if L < 1e-11:
                        break
                    T, R, MG, BR = predict(c, lm, np.log10(L), rho)
                    if counts.f_max(MG, BR)[0] >= thr:
                        break
                    last = lm
                res[thr] = last
            rows.append(dict(rho_core=rho, eps=eps, logM_bhl=np.log10(M_bhl), logMmin_f1=res[1.0], logMmin_f1pc=res[0.01],
                             grid_min=lm_lo))
    D = pd.DataFrame(rows)
    D["suppression_f1_dex"] = D.logM_bhl - D.logMmin_f1
    D["suppression_f1pc_dex"] = D.logM_bhl - D.logMmin_f1pc
    D.to_csv("data/bondi_margin.csv", index=False)
    print("\nmargin: disk BHL (eta=1, 10 Gyr, lgM = %.1f); allowed suppression of the nugget mass [dex] keeping f<1 / f<1%%"
          " (NaN: not excluded even at M_BHL; '>' when limited by the thick grid's lowest mass):" % np.log10(M_bhl))
    P = D.pivot(index="eps", columns="rho_core", values="suppression_f1_dex").round(1)
    Q = D.pivot(index="eps", columns="rho_core", values="suppression_f1pc_dex").round(1)
    print(P.astype(str).add(" / ").add(Q.astype(str)).to_string())
    return D


if __name__ == "__main__" and "--margin" in sys.argv:
    margin(c)
