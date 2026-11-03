"""N-body analysis of a TTV planet with an unseen perturber: grid search, MCMC, stability, forecasts.

    .venv/bin/python scripts/ttv_nbody.py koi1145 grid       [--workers 10]
    .venv/bin/python scripts/ttv_nbody.py koi1884_3p grid --seed koi1884   # start from the 2-planet fits
    .venv/bin/python scripts/ttv_nbody.py koi1145 solutions  [--window 15]
    .venv/bin/python scripts/ttv_nbody.py koi1145 ensemble   [--window 4]
    .venv/bin/python scripts/ttv_nbody.py koi1145 mcmc       [--steps 60000] [--resume]
    .venv/bin/python scripts/ttv_nbody.py koi1145 analyse    [--samples 300]
    .venv/bin/python scripts/ttv_nbody.py koi1145 longterm   [--orbits 1e7]

Systems are defined in SYSTEMS below (star mass from Berger et al. 2020, measured
times from results/holczer_flagged plus Holczer et al. 2016 for the epochs we did
not time, mass bounds of the transiting planet from its radius). The model is
ttv/nbody.py: the transiting planet(s) and one unseen planet X, coplanar and
edge-on; X's mass is m sin i.

grid: fits from a grid of starting periods (0.35-0.85 and 1.15-6 times the period
of the first planet), phases and masses of X, with the MEGNO of each solution.
solutions: the best stable and best chaotic fit per 1 % in the period of X within a
chi^2 window, with the RV amplitude of X and the transit forecast for 2026-2028.
ensemble: transit forecast spread over all acceptable stable solutions (with one
transiting planet the perturber is not unique, so this is the honest uncertainty).
mcmc / analyse: emcee around the best stable solution (plus a common factor on the
timing errors), then stability and forecasts for posterior samples.
longterm: the best stable solution integrated for --orbits orbits (escape or a close
encounter within 3 mutual Hill radii stops it). Writes results/nbody/<system>/.
"""

import argparse
import json
import sys
import time as clock
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ttv.nbody import M_EARTH, M_JUP, TTVSystem, load_groups, load_times

H = ROOT / "results" / "holczer_flagged"
SYSTEMS = {
    "koi1145": {"star_mass": 1.106,
                "planets": {"K01145.01": (H / "K01145.01", H / "K01145.01" / "holczer_times.csv", (1.0, 40.0))}},
    "koi1884": {"star_mass": 0.838,
                "planets": {"K01884.01": (H / "K01884.01", H / "K01884.01" / "holczer_times.csv", (2.0, 60.0))}},
    # with the inner candidate .02 (4.78 d, 1.7 R_Earth), timed in groups of 32 transits
    "koi1884_3p": {"star_mass": 0.838,
                   "planets": {"K01884.01": (H / "K01884.01", H / "K01884.01" / "holczer_times.csv", (2.0, 60.0))},
                   "grouped": {"K01884.02": (ROOT / "results" / "nbody" / "koi1884" / "K01884.02" / "group_times.csv",
                                             (1.0, 15.0))}},
}
BKJD_2026, BKJD_2029 = 6208.5, 7304.5
SYSTEM = None


def make_system(name):
    cfg = SYSTEMS[name]
    observed = {k: load_times(d, extra) for k, (d, extra, _) in cfg["planets"].items()}
    bounds = {k: mb for k, (_, _, mb) in cfg["planets"].items()}
    grouped = {k: load_groups(path) for k, (path, _) in cfg.get("grouped", {}).items()}
    bounds.update({k: mb for k, (_, mb) in cfg.get("grouped", {}).items()})
    return TTVSystem(cfg["star_mass"], observed, bounds, grouped=grouped)


def _init(name):
    global SYSTEM
    SYSTEM = make_system(name)


def fit_one(job):
    PX, phase, mX = job
    lo, hi = SYSTEM.bounds(PX)
    x0 = np.clip(SYSTEM.start(PX, phase, mX), lo + 1e-9, hi - 1e-9)
    try:
        r = least_squares(SYSTEM.residuals, x0, bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    except Exception as exc:
        return {"PX0": PX, "phase0": phase, "error": str(exc)[:100]}
    return {"PX0": PX, "phase0": phase, "mX0": mX, "chi2": float(np.sum(r.fun**2)), "n": len(r.fun),
            "p": r.x.tolist(), "megno": SYSTEM.megno(r.x)}


def grid(name, out, workers):
    s = make_system(name)
    P = s.ephem[s.names[0]][1]
    periods = np.concatenate([np.geomspace(0.35 * P, 0.85 * P, 60), np.geomspace(1.15 * P, 6 * P, 100)])
    jobs = [(PX, ph, mX) for PX in periods for ph in (0.0, 0.25, 0.5, 0.75) for mX in (100.0, 1000.0)]
    with Pool(workers, initializer=_init, initargs=(name,)) as pool, (out / "grid.jsonl").open("w") as fh:
        for i, res in enumerate(pool.imap_unordered(fit_one, jobs, chunksize=4)):
            fh.write(json.dumps(res) + "\n")
            if i % 200 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    no_x = s.start(10 * P, 0.3, 1e-3)
    lo, hi = s.bounds(10 * P)
    lo[-1], hi[-1] = 1e-4, 1e-3
    r = least_squares(s.residuals, np.clip(no_x, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale="jac")
    (out / "no_perturber.json").write_text(json.dumps({"chi2": float(np.sum(r.fun**2)), "n": len(r.fun)}))


def fit_seeded(job):
    """Refit from a full parameter vector (a solution of a smaller system with planets added)."""
    x0, PX = np.array(job[0]), job[1]
    lo, hi = SYSTEM.bounds(PX)
    x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
    try:
        r = least_squares(SYSTEM.residuals, x0, bounds=(lo, hi), x_scale="jac", max_nfev=1500)
    except Exception as exc:
        return {"PX0": PX, "error": str(exc)[:100]}
    return {"PX0": PX, "phase0": None, "mX0": float(x0[-1]), "chi2": float(np.sum(r.fun**2)), "n": len(r.fun),
            "p": r.x.tolist(), "megno": SYSTEM.megno(r.x)}


def seeded_grid(name, out, seed, workers, delta=40.0):
    """Start from every fit of the system `seed` within chi2 < best + delta and insert the planets that
    `seed` lacks (at their reference ephemeris, small mass, circular), then refit everything."""
    s = make_system(name)
    base = make_system(seed)
    g = pd.read_json(ROOT / "results" / "nbody" / seed / "grid.jsonl", lines=True)
    g = g[g.chi2 < g.chi2.min() + delta]
    jobs = []
    for _, row in g.iterrows():
        old = dict(zip(base.names + ["X"], np.array(row.p).reshape(-1, 5)))
        x = []
        for pname in s.names:
            if pname in old:
                x += list(old[pname])
            else:
                T0, P = s.ephem[pname]
                T0 = T0 + P * np.ceil((s.t_start + 0.5 * P - T0) / P)
                x += [P, T0, 0.0, 0.0, float(np.sqrt(np.prod(s.mass_bounds[pname])))]
        x += list(old["X"])
        jobs.append((x, float(old["X"][0])))
    print(f"{len(jobs)} seeds from {seed}", flush=True)
    with Pool(workers, initializer=_init, initargs=(name,)) as pool, (out / "grid.jsonl").open("w") as fh:
        for i, res in enumerate(pool.imap_unordered(fit_seeded, jobs)):
            fh.write(json.dumps(res) + "\n")
            if i % 20 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    (out / "no_perturber.json").write_text((ROOT / "results" / "nbody" / seed / "no_perturber.json").read_text())


def forecast(s, p, inc_X=90.0):
    t = s.transit_times(p, inc_X, 0.0, t_end=BKJD_2029 + 300)[s.names[0]]
    return t[(t > BKJD_2026) & (t < BKJD_2029)]


def solutions(name, out, window):
    s = make_system(name)
    g = pd.read_json(out / "grid.jsonl", lines=True)
    g = g[g.chi2.notna()]
    best = g.chi2.min()
    dof = int(g.n.iloc[0]) - s.n_params
    red = best / max(dof, 1)
    g["PX"] = g.p.apply(lambda p: p[-5])
    g["stable"] = g.megno.between(1.0, 2.2)          # negative MEGNO: numerical trouble, not regular
    keep = g[g.chi2 < best + window * red].copy()
    keep["bin"] = np.round(np.log(keep.PX) / 0.01)
    keep = keep.sort_values("chi2").drop_duplicates(["bin", "stable"])
    rows = []
    T0, P = s.ephem[s.names[0]]
    for _, r in keep.iterrows():
        p = np.array(r.p)
        f = forecast(s, p)
        rows.append({"PX": r.PX, "mX_earth": p[-1], "eX": p[-3]**2 + p[-2]**2, "m_planet": p[4], "e_planet": p[2]**2 + p[3]**2,
                     "chi2": r.chi2, "megno": r.megno, "K_X_ms": s.rv_amplitude(p),
                     "next_2026": float(f[0]) if len(f) else np.nan,
                     "next_2026_vs_linear_h": float((f[0] - (T0 + np.round((f[0] - T0) / P) * P)) * 24) if len(f) else np.nan,
                     "p": json.dumps(list(p))})
    sol = pd.DataFrame(rows).sort_values("PX")
    sol.to_csv(out / "solutions.csv", index=False)
    no_x = json.loads((out / "no_perturber.json").read_text())
    print(f"{name}: no perturber chi2 {no_x['chi2']:.0f} for {no_x['n']} points; best {best:.1f} (dof {dof}, reduced {red:.1f}); "
          f"{len(g)} fits, {g.stable.mean():.0%} stable")
    print(sol.drop(columns="p").round(3).to_string(index=False))
    plot_grid(name, out, s, g, sol)


def plot_grid(name, out, s, g, sol):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    best = g.chi2.min()
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.4))
    ax = axes[0]
    ax.scatter(g.PX, g.chi2, s=4, color="0.75", label="all fits")
    st = sol.megno.between(1.0, 2.2)
    ax.scatter(sol.PX[st], sol.chi2[st], s=18, color="#2a6fdb", label="acceptable, stable")
    ax.scatter(sol.PX[~st], sol.chi2[~st], s=18, marker="x", color="#d1495b", label="acceptable, chaotic")
    P = s.ephem[s.names[0]][1]
    for r in (1 / 2, 2 / 3, 3 / 4, 4 / 3, 3 / 2, 2, 3):
        ax.axvline(P * r, color="0.85", lw=0.8, zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(best * 0.9, best * 30)
    ax.set_xlabel("Period of the unseen planet [d]")
    ax.set_ylabel("chi^2")
    ax.legend(fontsize=8)
    ax.set_title(name)
    ax = axes[1]
    ax.scatter(sol.PX[st], sol.mX_earth[st] / 317.8, s=18, color="#2a6fdb")
    ax.scatter(sol.PX[~st], sol.mX_earth[~st] / 317.8, s=18, marker="x", color="#d1495b")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Period of the unseen planet [d]")
    ax.set_ylabel("m sin i [M_Jup]")
    ax = axes[2]
    tc, err = s.observed[s.names[0]]
    T0, P = s.ephem[s.names[0]]
    n = np.round((tc - T0) / P)
    ax.errorbar(tc, (tc - T0 - n * P) * 24, yerr=err * 24, fmt="o", ms=3, color="k", label="observed")
    if st.any():
        b = sol[st].sort_values("chi2").iloc[0]
        mt = s.transit_times(np.array(json.loads(b.p)))[s.names[0]]
        mt = mt[(mt > tc.min() - P) & (mt < tc.max() + P)]
        nm = np.round((mt - T0) / P)
        ax.plot(mt, (mt - T0 - nm * P) * 24, color="#2a6fdb",
                label=f"best stable: X at {b.PX:.2f} d, {b.mX_earth / 317.8:.2f} M_Jup")
    ax.set_xlabel("Time [BKJD]")
    ax.set_ylabel("O - C [h]")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "grid.png", dpi=140)


# --- MCMC ---------------------------------------------------------------------------
LO = HI = None


def _init_mcmc(name, lo, hi):
    global SYSTEM, LO, HI
    SYSTEM, LO, HI = make_system(name), lo, hi


def log_prob(theta):
    if np.any(theta < LO) or np.any(theta > HI):
        return -np.inf
    p, ln_f = theta[:-1], theta[-1]
    for k in range(len(p) // 5):
        if p[5 * k + 2] ** 2 + p[5 * k + 3] ** 2 >= 0.9:
            return -np.inf
    r = SYSTEM.residuals(p)
    return -0.5 * np.sum(r**2) / np.exp(2 * ln_f) - len(r) * ln_f


def mcmc_bounds(s, start):
    lo, hi = s.bounds(start[-5])
    lo[1::5][:len(s.names)] = start[1::5][:len(s.names)] - 2.0
    hi[1::5][:len(s.names)] = start[1::5][:len(s.names)] + 2.0
    lo[-4], hi[-4] = start[-4] - 0.5 * start[-5], start[-4] + 0.5 * start[-5]
    return np.append(lo, -1.0), np.append(hi, 2.0)


def mcmc(name, out, steps, walkers, workers, resume):
    import emcee
    s = make_system(name)
    sol = pd.read_csv(out / "solutions.csv")
    best = sol[sol.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
    start = np.array(json.loads(best.p))
    lo, hi = mcmc_bounds(s, start)
    previous = None
    if resume:
        previous = dict(np.load(out / "mcmc_chain.npz"))
        p0 = previous["chain"][-1]
    else:
        rng = np.random.default_rng(5)
        dof = s.n_obs - s.n_params
        theta0 = np.append(start, np.log(np.sqrt(max(best.chi2 / dof, 1.0))))
        scale = np.abs(theta0) * 1e-6 + np.tile([1e-5, 1e-3, 0.01, 0.01, 0.5], len(theta0) // 5 + 1)[:len(theta0)]
        scale[-1] = 0.02
        p0 = np.clip(theta0 + scale * rng.normal(size=(walkers, len(theta0))), lo + 1e-9, hi - 1e-9)

    def save(sampler):
        chain, lp = sampler.get_chain(), sampler.get_log_prob()
        if previous is not None:
            chain, lp = np.concatenate([previous["chain"], chain]), np.concatenate([previous["log_prob"], lp])
        np.savez(out / "mcmc_chain.npz", chain=chain, log_prob=lp, lo=lo, hi=hi)

    with Pool(workers, initializer=_init_mcmc, initargs=(name, lo, hi)) as pool:
        sampler = emcee.EnsembleSampler(p0.shape[0], p0.shape[1], log_prob, pool=pool)
        for i, _ in enumerate(sampler.sample(p0, iterations=steps)):
            if (i + 1) % 2000 == 0:
                tau = sampler.get_autocorr_time(tol=0)
                print(f"{i + 1}/{steps} acceptance {np.mean(sampler.acceptance_fraction):.2f} max autocorr {np.nanmax(tau):.0f}",
                      flush=True)
                save(sampler)
    save(sampler)


def _evaluate(theta):
    p = theta[:-1]
    f = forecast(SYSTEM, p)
    return {"megno": SYSTEM.megno(p), "K": SYSTEM.rv_amplitude(p), "future": f.tolist()}


def analyse(name, out, n_samples, workers):
    import emcee
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s = make_system(name)
    z = np.load(out / "mcmc_chain.npz")
    chain = z["chain"]
    burn = chain.shape[0] // 2
    tau = emcee.autocorr.integrated_time(chain[burn:], tol=0)
    flat = chain[burn:].reshape(-1, chain.shape[2])
    k = len(s.names)
    cols = {}
    for j, pname in enumerate(s.names + ["X"]):
        P, T0, sc, ss, m = (flat[:, 5 * j + i] for i in range(5))
        cols[f"P_{pname}"], cols[f"m_{pname}"], cols[f"e_{pname}"] = P, m, sc**2 + ss**2
        cols[f"w_{pname}_deg"] = np.degrees(np.arctan2(ss, sc))
    cols["m_X_jup"] = cols["m_X"] * M_EARTH / M_JUP
    cols["f"] = np.exp(flat[:, -1])
    df = pd.DataFrame(cols)
    rng = np.random.default_rng(6)
    pick = rng.choice(len(flat), size=min(n_samples, len(flat)), replace=False)
    with Pool(workers, initializer=_init, initargs=(name,)) as pool:
        ev = pool.map(_evaluate, list(flat[pick]))
    smp = df.iloc[pick].reset_index(drop=True)
    smp["megno"] = [e["megno"] for e in ev]
    smp["K_X_ms"] = [e["K"] for e in ev]
    smp["stable"] = smp.megno.between(1.0, 2.2)
    smp.to_csv(out / "mcmc_samples.csv", index=False)
    T0, P = s.ephem[s.names[0]]
    fut = [np.array(e["future"]) for e in ev]
    n_ev = min(len(f) for f in fut)
    fc = []
    for i in range(n_ev):
        t = np.array([f[i] for f in fut])
        lin = T0 + np.round((np.median(t) - T0) / P) * P
        fc.append({"linear_bkjd": lin, "all": list(np.percentile(t, [16, 50, 84])),
                   "stable": list(np.percentile(t[smp.stable.values], [16, 50, 84])) if smp.stable.sum() > 5 else None})
    summary = {"steps": int(chain.shape[0]), "walkers": int(chain.shape[1]), "max_autocorr": float(tau.max()),
               "posterior": {c: list(np.percentile(df[c], [16, 50, 84])) for c in df.columns},
               "posterior_stable": {c: list(np.percentile(smp[c][smp.stable], [16, 50, 84])) for c in df.columns}
               if smp.stable.sum() > 5 else None,
               "frac_stable": float(smp.stable.mean()), "K_X_ms": list(np.percentile(smp.K_X_ms, [16, 50, 84])),
               "forecast": fc}
    (out / "mcmc_summary.json").write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps({k_: v for k_, v in summary.items() if k_ not in ("forecast", "posterior_stable")}, indent=1, default=float))
    print("forecast (BKJD, 16/50/84 %):")
    for f in fc:
        print(f"  linear {f['linear_bkjd']:.2f}  all {np.round(f['all'], 2)}  stable {np.round(f['stable'], 2) if f['stable'] else '-'}")

    fig, axes = plt.subplots(1, 4, figsize=(19, 4.2))
    for ax, (x, y) in zip(axes[:3], (("P_X", "m_X_jup"), (f"m_{s.names[0]}", f"e_{s.names[0]}"), ("e_X", f"e_{s.names[0]}"))):
        ax.plot(df[x][::20], df[y][::20], ",", color="0.7")
        ax.scatter(smp[x][smp.stable], smp[y][smp.stable], s=6, color="#2a6fdb", label="stable")
        ax.scatter(smp[x][~smp.stable], smp[y][~smp.stable], s=6, marker="x", color="#d1495b", label="chaotic")
        ax.set_xlabel(x)
        ax.set_ylabel(y)
    axes[0].legend(fontsize=8)
    ax = axes[3]
    ax.hist(smp.K_X_ms, bins=30, color="#2a6fdb")
    ax.set_xlabel("RV semi-amplitude of X [m/s]")
    fig.suptitle(name)
    fig.tight_layout()
    fig.savefig(out / "mcmc.png", dpi=130)


def longterm(name, out, orbits):
    import rebound
    s = make_system(name)
    sol = pd.read_csv(out / "solutions.csv")
    best = sol[sol.megno.between(1.0, 2.2)].sort_values("chi2").iloc[0]
    p = np.array(json.loads(best.p))
    planets, order = s.planets(p)
    labels = s.names + ["X"]
    names = [labels[i] for i in order]
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=s.star_mass)
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = planets[0].period / 30
    ps = sim.particles
    hill = min(((ps[i].m + ps[i + 1].m) / (3 * s.star_mass)) ** (1 / 3) * 0.5 * (ps[i].a + ps[i + 1].a)
               for i in range(1, len(planets)))
    sim.exit_min_distance = 3 * hill
    sim.exit_max_distance = 10.0
    t_end = orbits * planets[0].period
    e_max = {n: 0.0 for n in names}
    status, t_stop, t0 = "survived", t_end, clock.time()
    for t in np.linspace(0, t_end, 2001)[1:]:
        try:
            sim.integrate(t, exact_finish_time=0)
        except (rebound.Escape, rebound.Encounter) as exc:
            status, t_stop = type(exc).__name__.lower(), sim.t
            break
        for k_, n in enumerate(names, start=1):
            e_max[n] = max(e_max[n], ps[k_].orbit(primary=ps[0]).e)
    res = {"PX": best.PX, "status": status, "years": t_stop / 365.25, "e_max": e_max, "cpu_s": round(clock.time() - t0)}
    (out / "longterm.json").write_text(json.dumps(res, indent=2, default=float))
    print(res)


def ensemble(name, out, window):
    """Forecast from every acceptable stable grid solution: the perturber is not unique for a single
    transiting planet, so the spread over the family is the honest uncertainty."""
    from astropy.time import Time
    s = make_system(name)
    sol = pd.read_csv(out / "solutions.csv")
    best = sol.chi2.min()
    dof = s.n_obs - s.n_params
    red = max(best / dof, 1.0)
    use = sol[sol.megno.between(1.0, 2.2) & (sol.chi2 < best + window * red)]
    T0, P = s.ephem[s.names[0]]
    fut = [forecast(s, np.array(json.loads(r.p))) for _, r in use.iterrows()]
    rows = []
    n = np.round((fut[0] - T0) / P)
    for k, nk in enumerate(n):
        t = np.array([f[np.argmin(np.abs(np.round((f - T0) / P) - nk))] for f in fut])
        lin = T0 + nk * P
        rows.append({"date": Time(np.median(t) + 2454833, format="jd").iso[:10], "linear_bkjd": lin,
                     "min_bkjd": t.min(), "median_bkjd": np.median(t), "max_bkjd": t.max(),
                     "offset_h_min": (t.min() - lin) * 24, "offset_h_median": (np.median(t) - lin) * 24,
                     "offset_h_max": (t.max() - lin) * 24, "n_solutions": len(t)})
    fc = pd.DataFrame(rows)
    fc.to_csv(out / "forecast.csv", index=False)
    print(f"{name}: {len(use)} stable solutions with chi2 < {best:.1f} + {window} x {red:.2f}; "
          f"periods of X {use.PX.min():.1f}-{use.PX.max():.1f} d, m sin i {use.mX_earth.min():.0f}-{use.mX_earth.max():.0f} M_Earth, "
          f"K {use.K_X_ms.min():.1f}-{use.K_X_ms.max():.1f} m/s")
    print(use.drop(columns="p").round(2).to_string(index=False))
    print(fc.round(2).to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("system", choices=sorted(SYSTEMS))
    parser.add_argument("step", choices=["grid", "solutions", "ensemble", "mcmc", "analyse", "longterm"])
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--window", type=float, default=15.0)
    parser.add_argument("--steps", type=int, default=60000)
    parser.add_argument("--walkers", type=int, default=48)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--samples", type=int, default=300)
    parser.add_argument("--orbits", type=float, default=1e7)
    parser.add_argument("--seed", default=None, help="grid: start from the fits of this (smaller) system instead")
    args = parser.parse_args()
    out = ROOT / "results" / "nbody" / args.system
    out.mkdir(parents=True, exist_ok=True)
    if args.step == "grid" and args.seed:
        seeded_grid(args.system, out, args.seed, args.workers)
    elif args.step == "grid":
        grid(args.system, out, args.workers)
    elif args.step == "solutions":
        solutions(args.system, out, args.window)
    elif args.step == "ensemble":
        ensemble(args.system, out, args.window)
    elif args.step == "mcmc":
        mcmc(args.system, out, args.steps, args.walkers, args.workers, args.resume)
    elif args.step == "analyse":
        analyse(args.system, out, args.samples, args.workers)
    else:
        longterm(args.system, out, args.orbits)


if __name__ == "__main__":
    main()
