"""KOI-190: MCMC (emcee) of the triple model of scripts/koi190_triple.py with the eclipse-depth constraint.

    .venv/bin/python scripts/koi190_mcmc.py run [--walkers 32 --steps 6000 --workers 8]
    .venv/bin/python scripts/koi190_mcmc.py analyse [--burn 2000]

Parameters: m_C, P3, sqrt(e)cos w, sqrt(e)sin w, M3, inc3, node3 (as in koi190_triple) plus the mass of star A
with a Gaussian prior 1.2 +- 0.2 Msun (KIC DR25 gives 1.30 for a diluted light curve; Teff 5372 K, logg 3.81), so
the unknown primary mass is folded into the errors; m_B follows from K_A and m_A. Mean anomaly and node are
wrapped. The timing errors are scaled by sqrt(chi2_min / dof) = sqrt(201.6 / 75) = 1.64 (red noise in the O-C).
Walkers start around the best retrograde solution of the mass profile. `analyse` also computes the tilt of the
eclipsing pair by the TESS epoch (2024) for every kept sample and flags samples it would push off the observed
TESS duration (|delta i| > 0.6 deg, about 3 sigma from the stretch 0.90 +- 0.05).
Writes results/fp_ss_shallow/K00190.01/mcmc_chain.npz and mcmc_summary.json.
"""

import argparse
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ["KOI190_CONSTRAIN_INCL"] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np                                                   # noqa: E402

import koi190_triple as k                                            # noqa: E402

D = k.D
ERR_SCALE2 = 201.6 / 75
MA_PRIOR = (1.2, 0.2)


def wrap(p):
    q = np.array(p, dtype=float)
    q[4] = (q[4] + 180.0) % 360.0 - 180.0
    q[6] = (q[6] + 180.0) % 360.0 - 180.0
    return q


def log_prob(theta):
    q = wrap(theta)
    mC, P3, secw, sesw, _, inc3, _, mA = q
    if not (0.001 < mC < 1.0 and 240 < P3 < 300 and secw**2 + sesw**2 < 0.9 and 0 < inc3 < 180 and 0.6 < mA < 2.0):
        return -np.inf
    r = k.residuals(q[:7], mA)
    lp = -0.5 * np.sum(r**2) / ERR_SCALE2 - 0.5 * ((mA - MA_PRIOR[0]) / MA_PRIOR[1]) ** 2
    return lp if np.isfinite(lp) else -np.inf


def run(walkers, steps, workers):
    import emcee
    prof = json.loads((D / "triple_profile_mA1.json").read_text())
    best = min((r for r in prof if "chi2" in r and r["mutual_inc_deg"] > 90), key=lambda r: r["chi2"])
    p0 = np.append(best["p"], 1.0)
    rng = np.random.default_rng(3)
    scale = np.array([0.005, 0.2, 0.02, 0.02, 2.0, 1.0, 1.0, 0.02])
    start = p0 + scale * rng.standard_normal((walkers, len(p0)))
    out = D / "mcmc_chain.npz"
    with Pool(workers) as pool:
        s = emcee.EnsembleSampler(walkers, len(p0), log_prob, pool=pool)
        for i, _ in enumerate(s.sample(start, iterations=steps), 1):
            if i % 250 == 0 or i == steps:
                np.savez(out, chain=s.get_chain(), lnp=s.get_log_prob())
                try:
                    tau = np.max(s.get_autocorr_time(tol=0))
                except Exception:                                    # noqa: BLE001
                    tau = np.nan
                print(f"{i}/{steps}  acceptance {np.mean(s.acceptance_fraction):.2f}  max autocorr {tau:.0f}",
                      flush=True)


def analyse(burn, thin, workers):
    d = np.load(D / "mcmc_chain.npz")
    chain, lnp = d["chain"][burn::thin], d["lnp"][burn::thin]
    flat = np.array([wrap(x) for x in chain.reshape(-1, chain.shape[-1])])
    e3 = flat[:, 2] ** 2 + flat[:, 3] ** 2
    imut = k.mutual_inclination(flat[:, 5], flat[:, 6])
    with Pool(workers) as pool:
        tess = np.array(pool.starmap(k.incl_drift, [(x[:7], x[7], 5350.0) for x in flat]))
    ok = np.abs(tess) < 0.6
    mtot = flat[:, 7] + np.array([k.m_b(m) for m in flat[:, 7]]) + flat[:, 0]
    a3 = (mtot * (flat[:, 1] / 365.25) ** 2) ** (1 / 3)
    kg = (2 * np.pi * a3 * 1.496e8 / (flat[:, 1] * 86400) * flat[:, 0] / mtot * np.abs(np.sin(np.radians(flat[:, 5])))
          / np.sqrt(1 - e3**2))

    def q(x):
        lo, med, hi = np.percentile(x, [16, 50, 84])
        return {"median": float(med), "minus": float(med - lo), "plus": float(hi - med),
                "p2.5": float(np.percentile(x, 2.5)), "p97.5": float(np.percentile(x, 97.5))}
    res = {"n_samples": int(len(flat)), "burn": burn, "thin": thin, "err_scale2": ERR_SCALE2,
           "fraction_tess_ok": float(ok.mean()), "chi2_min": float(-2 * lnp.max() * ERR_SCALE2)}
    for tag, m in [("all", np.ones(len(flat), bool)), ("tess_ok", ok)]:
        res[tag] = {"m_C": q(flat[m, 0]), "P3": q(flat[m, 1]), "e3": q(e3[m]), "mutual_inc": q(imut[m]),
                    "inc3": q(flat[m, 5]), "m_A": q(flat[m, 7]), "a3_au": q(a3[m]), "K_gamma_kms": q(kg[m]),
                    "tilt_by_tess_deg": q(tess[m])}
    (D / "mcmc_summary.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["run", "analyse"])
    ap.add_argument("--walkers", type=int, default=32)
    ap.add_argument("--steps", type=int, default=6000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--burn", type=int, default=2000)
    ap.add_argument("--thin", type=int, default=20)
    a = ap.parse_args()
    if a.step == "run":
        run(a.walkers, a.steps, a.workers)
    else:
        analyse(a.burn, a.thin, a.workers)
