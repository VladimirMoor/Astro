"""MCMC (emcee) around the best stable N-body solution of Kepler-603, then its stability.

    .venv/bin/python scripts/kepler603_mcmc.py run [--steps 30000 --walkers 64 --workers 10] [--resume]
    .venv/bin/python scripts/kepler603_mcmc.py analyse [--samples 400 --workers 10]

Parameters: the 15 of kepler603_dynamics.py (P, T0, sqrt(e) cos w, sqrt(e) sin w and
mass of b, c, X; coplanar, edge-on) plus ln f, a common factor on the timing errors
(the best fit has reduced chi^2 ~ 3). Priors: uniform within dyn.bounds (mass of b
from 1 M_Earth), uniform in sqrt(e) cos w / sqrt(e) sin w (uniform in e and w), and
the transit duration of b: the stellar density from the transit shape for a
circular orbit (0.353 solar) over the true stellar density, ((1 + e sin w) / sqrt(1 - e^2))^3, is set by
--density-ratio/--density-err. The first run (tag '') used 1.0 +- 0.22, a unit error: Fulton & Petigura's
0.35 is g/cm3 = 0.25 solar. Corrected (tag '_v2'): 1.2 +- 0.25, between the density from the transit of the
nearly circular c (0.308 solar -> 1.15) and the raw isochrone density (0.25 solar -> 1.42).
--init <npz>: start the walkers from the last step of an earlier chain.
Start: the best stable solution in dynamics_solutions.csv (period of X ~ 62.85 d).

"run" writes results/kepler603/mcmc_chain.npz. "analyse" discards the first half,
summarises the posterior, integrates a random subset of posterior samples with
REBOUND (MEGNO over 1e5 orbits of b), forecasts transits of c and the RV
semi-amplitude of X, and writes mcmc_summary.json, mcmc_samples.csv, mcmc.png.
"""

import argparse
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn

OUT = dyn.OUT
NAMES = ["P_b", "T0_b", "secw_b", "sesw_b", "m_b", "P_c", "T0_c", "secw_c", "sesw_c", "m_c",
         "P_X", "T0_X", "secw_X", "sesw_X", "m_X", "ln_f"]
# first run: 1.0 +- 0.22 (wrong, see docstring). Read from the environment so that spawned pool workers see it.
import os
DENSITY_RATIO = float(os.environ.get("K603_DENSITY_RATIO", 1.0))
DENSITY_RATIO_ERR = float(os.environ.get("K603_DENSITY_ERR", 0.22))
TAG = os.environ.get("K603_TAG", "")

DATA, EPHEM = dyn.load_data()
_best = pd.read_csv(OUT / "dynamics_solutions.csv")
_best = _best[_best.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
START = np.array(json.loads(_best.p))
LO, HI = map(np.array, dyn.bounds(_best.PX))
LO[[0, 5]] -= 0.2; HI[[0, 5]] += 0.2
LO[[1, 6]] -= 5.0; HI[[1, 6]] += 5.0
LO[4] = 1.0
LO[11], HI[11] = START[11] - 0.5 * START[10], START[11] + 0.5 * START[10]
LO, HI = np.append(LO, -1.0), np.append(HI, 2.0)


def log_prob(theta):
    if np.any(theta < LO) or np.any(theta > HI):
        return -np.inf
    p, ln_f = theta[:15], theta[15]
    eb = p[2] ** 2 + p[3] ** 2
    if eb >= 0.9 or p[7] ** 2 + p[8] ** 2 >= 0.9 or p[12] ** 2 + p[13] ** 2 >= 0.9:
        return -np.inf
    sin_w = p[3] / np.sqrt(eb) if eb > 0 else 0.0
    ratio = ((1 + eb * sin_w) / np.sqrt(1 - eb**2)) ** 3
    lp = -0.5 * ((ratio - DENSITY_RATIO) / DENSITY_RATIO_ERR) ** 2
    r = dyn.residuals(p, DATA, EPHEM, False)
    f2 = np.exp(2 * ln_f)
    return lp - 0.5 * np.sum(r**2) / f2 - len(r) * ln_f


def run(steps, walkers, workers, resume=False, init=None, moves="stretch"):
    import emcee
    previous = None
    if resume:
        previous = dict(np.load(OUT / f"mcmc_chain{TAG}.npz"))       # eager: the file is overwritten below
        p0 = previous["chain"][-1]
        walkers = p0.shape[0]
    elif init:
        p0 = np.load(init)["chain"][-1]
        walkers = p0.shape[0]
    else:
        rng = np.random.default_rng(3)
        theta0 = np.append(START, np.log(np.sqrt(_best.chi2 / (_best.n - 15))))
        scale = np.array([1e-5, 1e-3, 0.01, 0.01, 0.5, 1e-4, 1e-3, 0.01, 0.01, 2.0, 1e-3, 0.01, 0.005, 0.005, 3.0, 0.02])
        p0 = theta0 + scale * rng.normal(size=(walkers, len(theta0)))
        p0 = np.clip(p0, LO + 1e-9, HI - 1e-9)

    def save(sampler):
        chain, lp = sampler.get_chain(), sampler.get_log_prob()
        if previous is not None:
            chain = np.concatenate([previous["chain"], chain])
            lp = np.concatenate([previous["log_prob"], lp])
        np.savez(OUT / f"mcmc_chain{TAG}.npz", chain=chain, log_prob=lp, names=NAMES)

    with Pool(workers) as pool:
        mv = None if moves == "stretch" else [(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)]
        sampler = emcee.EnsembleSampler(walkers, p0.shape[1], log_prob, pool=pool, moves=mv)
        for i, _ in enumerate(sampler.sample(p0, iterations=steps)):
            if (i + 1) % 2000 == 0:
                try:
                    tau = sampler.get_autocorr_time(tol=0)
                    print(f"{i + 1}/{steps}  acceptance {np.mean(sampler.acceptance_fraction):.2f}  "
                          f"max autocorr {np.nanmax(tau):.0f} steps", flush=True)
                except Exception:
                    print(f"{i + 1}/{steps}", flush=True)
                save(sampler)
    save(sampler)


def derived(theta):
    p = theta[:15]
    return {"e_b": p[2] ** 2 + p[3] ** 2, "e_c": p[7] ** 2 + p[8] ** 2, "e_X": p[12] ** 2 + p[13] ** 2,
            "w_b_deg": np.degrees(np.arctan2(p[3], p[2])), "m_X_jup": p[14] * dyn.M_EARTH / dyn.M_JUP,
            "period_ratio_X_b": p[10] / p[0], "period_ratio_c_X": p[5] / p[10]}


def evaluate(theta):
    """MEGNO, RV amplitude of X and the transits of c in 2026-2028 for one posterior sample."""
    from kepler603_solutions import BKJD_2026, BKJD_2029, long_times, rv_amplitude
    p = theta[:15]
    c = long_times(p, BKJD_2029 + 300)["c"]
    return {"megno": dyn.megno(p), "K_X_ms": rv_amplitude(p[14], p[10], p[12] ** 2 + p[13] ** 2),
            "c_future": c[(c > BKJD_2026) & (c < BKJD_2029)].tolist()}


def analyse(n_samples, workers):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from kepler603_solutions import TESS_S74

    z = np.load(OUT / f"mcmc_chain{TAG}.npz")
    chain, lp = z["chain"], z["log_prob"]
    burn = chain.shape[0] // 2
    flat = chain[burn:].reshape(-1, chain.shape[2])
    flat_lp = lp[burn:].reshape(-1)
    df = pd.DataFrame(flat, columns=NAMES)
    for k, v in derived(flat.T).items():
        df[k] = v
    df["f"] = np.exp(df.ln_f)
    q = df.quantile([0.16, 0.5, 0.84]).T
    print(q.round(5).to_string())
    rng = np.random.default_rng(4)
    pick = rng.choice(len(flat), size=n_samples, replace=False)
    with Pool(workers) as pool:
        ev = pool.map(evaluate, list(flat[pick]))
    s = df.iloc[pick].reset_index(drop=True)
    s["megno"] = [e["megno"] for e in ev]
    s["K_X_ms"] = [e["K_X_ms"] for e in ev]
    s["stable"] = s.megno.between(1.0, 2.2)
    fut = [e["c_future"] for e in ev]
    s.to_csv(OUT / f"mcmc_samples{TAG}.csv", index=False)

    T0c, Pc = EPHEM["c"]
    n_events = min(len(f) for f in fut)
    forecast = []
    for k in range(n_events):
        all_t = np.array([f[k] for f in fut])
        st_t = all_t[s.stable.values]
        n = np.round((np.median(all_t) - T0c) / Pc)
        row = {"linear_bkjd": T0c + n * Pc, "all": list(np.percentile(all_t, [2.5, 16, 50, 84, 97.5]))}
        if len(st_t) > 5:
            row["stable"] = list(np.percentile(st_t, [2.5, 16, 50, 84, 97.5]))
        forecast.append(row)
    summary = {"steps": int(chain.shape[0]), "walkers": int(chain.shape[1]), "burn": burn,
               "acceptance_proxy": float(np.mean(np.any(np.diff(chain[burn:], axis=0) != 0, axis=2))),
               "posterior": {k: list(q.loc[k]) for k in q.index},
               "max_log_prob": float(flat_lp.max()),
               "n_integrated": n_samples, "frac_stable": float(s.stable.mean()),
               "stable_by_m_b": {f"{lo}-{hi}": float(s.stable[(s.m_b >= lo) & (s.m_b < hi)].mean())
                                 if ((s.m_b >= lo) & (s.m_b < hi)).sum() else None
                                 for lo, hi in ((1, 5), (5, 10), (10, 20), (20, 60))},
               "K_X_ms": list(np.percentile(s.K_X_ms, [16, 50, 84])),
               "c_forecast": forecast}
    (OUT / f"mcmc_summary{TAG}.json").write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps({k: v for k, v in summary.items() if k != "posterior"}, indent=2, default=float))

    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    axes = axes.ravel()
    for ax, (x, y) in zip(axes[:4], (("P_X", "m_X_jup"), ("m_b", "e_b"), ("e_b", "e_X"), ("m_b", "m_c"))):
        ax.plot(df[x][::50], df[y][::50], ",", color="0.7", alpha=0.5)
        ax.scatter(s[x][s.stable], s[y][s.stable], s=6, color="#2a6fdb", label="stable (MEGNO < 2.2)")
        ax.scatter(s[x][~s.stable], s[y][~s.stable], s=6, marker="x", color="#d1495b", label="chaotic")
        ax.set_xlabel(x)
        ax.set_ylabel(y)
    axes[0].legend(fontsize=8)
    ax = axes[4]
    for i, f in enumerate(fut[:150]):
        f = np.array(f)
        n = np.round((f - T0c) / Pc)
        ax.plot(f, (f - T0c - n * Pc) * 24, color="#2a6fdb" if s.stable[i] else "#d1495b", alpha=0.15, lw=0.8)
    ax.set_xlabel("BKJD")
    ax.set_ylabel("O - C of c vs linear [h]")
    ax.set_title("c transits 2026-2028, posterior")
    ax = axes[5]
    ax.hist(s.K_X_ms, bins=30, color="#2a6fdb")
    ax.set_xlabel("RV semi-amplitude of X [m/s]")
    fig.tight_layout()
    fig.savefig(OUT / f"mcmc{TAG}.png", dpi=130)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["run", "analyse"])
    parser.add_argument("--steps", type=int, default=30000)
    parser.add_argument("--walkers", type=int, default=64)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--samples", type=int, default=400)
    parser.add_argument("--resume", action="store_true", help="continue the saved chain from its last step")
    parser.add_argument("--init", help="start walkers from the last step of this chain (.npz)")
    parser.add_argument("--tag", default="", help="suffix of the output files, e.g. _v2")
    parser.add_argument("--moves", choices=["stretch", "de"], default="stretch",
                        help="emcee proposal: stretch (default) or differential evolution (80%% DE, 20%% snooker)")
    parser.add_argument("--density-ratio", type=float, default=1.0)
    parser.add_argument("--density-err", type=float, default=0.22)
    args = parser.parse_args()
    os.environ["K603_TAG"], TAG = args.tag, args.tag
    os.environ["K603_DENSITY_RATIO"], os.environ["K603_DENSITY_ERR"] = str(args.density_ratio), str(args.density_err)
    DENSITY_RATIO, DENSITY_RATIO_ERR = args.density_ratio, args.density_err
    print(f"tag '{TAG}', density ratio prior {DENSITY_RATIO} +- {DENSITY_RATIO_ERR}", flush=True)
    if args.step == "run":
        run(args.steps, args.walkers, args.workers, args.resume, args.init, args.moves)
    else:
        analyse(args.samples, args.workers)
