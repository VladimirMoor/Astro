"""Nested sampling (dynesty, random-slice) of the Kepler-603 N-body posterior: the converged
replacement for the emcee run of kepler603_mcmc.py (tag _v2).

    .venv/bin/python scripts/kepler603_nested.py run [--nlive 1500 --workers 8] [--resume]
    .venv/bin/python scripts/kepler603_nested.py test           # short timing run
    .venv/bin/python scripts/kepler603_nested.py analyse
    K603_PX_LO=63.4 K603_NS_TAG=_v3hi .venv/bin/python scripts/kepler603_nested.py run --slices 40   # one mode

Why not emcee: the posterior is a thin, strongly curved surface. Along the straight line between two
walkers of the v2 chain ln L falls from -63 to -449 and comes back, so stretch and differential-evolution
moves (both straight-line proposals) are almost always rejected (2% and 0% acceptance; the autocorrelation
estimate grows with the chain length, ~32,700 steps after 300,000). Random-slice nested sampling moves
along random directions inside the live-point ellipsoids, needs no burn-in or autocorrelation estimate,
and gives the evidence.

Same likelihood as kepler603_mcmc.py v2: all transit times with no per-planet line removed, a common
error factor exp(ln_f), and the density prior on the transit duration of b, ratio 1.2 +- 0.25. Same uniform priors
(dyn.bounds around the best stable solution) except:
  * sqrt(e) cos w and sqrt(e) sin w of b: +-0.8 instead of +-0.4. A quarter of the v2 posterior sat at
    sqrt(e_b) cos w_b > 0.39, against the old bound; e < 0.9 is still required for every planet.
  * T0_b: within half a period of the best solution. Transits are matched to the nearest model transit,
    so T0_b + P_b gives the identical likelihood (the old 60-day range held three copies of each solution).
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

os.environ.setdefault("K603_DENSITY_RATIO", "1.2")
os.environ.setdefault("K603_DENSITY_ERR", "0.25")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_mcmc as mc  # noqa: E402

dyn = mc.dyn
OUT = mc.OUT
NAMES = mc.NAMES
DENSITY_RATIO, DENSITY_ERR = 1.2, 0.25

LO, HI = mc.LO.copy(), mc.HI.copy()
LO[[2, 3]], HI[[2, 3]] = -0.8, 0.8
LO[1], HI[1] = mc.START[1] - 0.5 * mc.START[0], mc.START[1] + 0.5 * mc.START[0]
# K603_PX_LO/K603_PX_HI restrict the period of X to one mode (read from the environment so that the spawned
# workers see the same box); K603_NS_TAG names the output files.
LO[10] = float(os.environ.get("K603_PX_LO", LO[10]))
HI[10] = float(os.environ.get("K603_PX_HI", HI[10]))
WIDTH = HI - LO
TAG = os.environ.get("K603_NS_TAG", "_v3")
CHECKPOINT = OUT / f"nested{TAG}.save"


def prior_transform(u):
    return LO + WIDTH * u


def loglike(theta):
    p, ln_f = theta[:15], theta[15]
    eb = p[2] ** 2 + p[3] ** 2
    if eb >= 0.9 or p[7] ** 2 + p[8] ** 2 >= 0.9 or p[12] ** 2 + p[13] ** 2 >= 0.9:
        return -1e100
    sin_w = p[3] / np.sqrt(eb) if eb > 0 else 0.0
    ratio = ((1 + eb * sin_w) / np.sqrt(1 - eb**2)) ** 3
    lp = -0.5 * ((ratio - DENSITY_RATIO) / DENSITY_ERR) ** 2
    r = dyn.residuals(p, mc.DATA, mc.EPHEM, False)
    return float(lp - 0.5 * np.sum(r**2) * np.exp(-2 * ln_f) - len(r) * ln_f)


def run(nlive, workers, resume, maxiter=None, dlogz=0.5, checkpoint=CHECKPOINT, seed=11, slices=None):
    import dynesty
    from dynesty.pool import Pool
    t0 = time.time()
    with Pool(workers, loglike, prior_transform) as pool:
        if resume:
            sampler = dynesty.NestedSampler.restore(str(checkpoint), pool=pool)
            sampler.run_nested(resume=True, checkpoint_file=str(checkpoint), checkpoint_every=600)
        else:
            sampler = dynesty.NestedSampler(pool.loglike, pool.prior_transform, len(NAMES), nlive=nlive,
                                            bound="multi", sample="rslice", pool=pool, queue_size=workers,
                                            slices=slices, rstate=np.random.default_rng(seed))
            sampler.run_nested(dlogz=dlogz, maxiter=maxiter, checkpoint_file=str(checkpoint),
                               checkpoint_every=600)
    res = sampler.results
    print(f"done in {(time.time() - t0) / 3600:.2f} h: {res.niter} iterations, {int(np.sum(res.ncall))} calls, "
          f"ln Z = {res.logz[-1]:.2f} +- {res.logzerr[-1]:.2f}", flush=True)
    return res


def derived(theta):
    p = theta[:15]
    return {"e_b": p[2] ** 2 + p[3] ** 2, "e_c": p[7] ** 2 + p[8] ** 2, "e_X": p[12] ** 2 + p[13] ** 2,
            "w_b_deg": np.degrees(np.arctan2(p[3], p[2])), "m_X_jup": p[14] * dyn.M_EARTH / dyn.M_JUP}


def analyse():
    import dynesty
    import pandas as pd
    sampler = dynesty.NestedSampler.restore(str(CHECKPOINT))
    res = sampler.results
    samples = res.samples_equal(rstate=np.random.default_rng(5))
    df = pd.DataFrame(samples, columns=NAMES)
    for k, v in derived(samples.T).items():
        df[k] = v
    df.to_csv(OUT / f"nested_samples{TAG}.csv", index=False)
    q = df.quantile([0.16, 0.5, 0.84]).T
    print(q.round(5).to_string())
    ess = float(np.exp(-np.sum(np.exp(res.logwt - res.logz[-1]) * (res.logwt - res.logz[-1]))))
    summary = {"niter": int(res.niter), "ncall": int(np.sum(res.ncall)), "nlive": int(res.nlive),
               "logz": float(res.logz[-1]), "logzerr": float(res.logzerr[-1]), "n_equal_samples": len(df),
               "kish_ess": ess, "max_loglike": float(res.logl.max()),
               "theta_max": dict(zip(NAMES, map(float, res.samples[np.argmax(res.logl)]))),
               "posterior": {k: list(map(float, q.loc[k])) for k in q.index},
               "P_X_range": [float(LO[10]), float(HI[10])], "slices": int(getattr(sampler, "slices", 0) or 0),
               "frac_secw_b_above_0.4": float((df.secw_b > 0.4).mean())}
    (OUT / f"nested_summary{TAG}.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: v for k, v in summary.items() if k != "posterior"}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["run", "test", "analyse"])
    parser.add_argument("--nlive", type=int, default=1500)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--slices", type=int, default=None, help="random slices per proposal (dynesty default 3 + ndim)")
    args = parser.parse_args()
    if args.step == "run":
        print(f"tag {TAG}, P_X in [{LO[10]:.3f}, {HI[10]:.3f}], seed {args.seed}, slices {args.slices}", flush=True)
        run(args.nlive, args.workers, args.resume, seed=args.seed, slices=args.slices)
    elif args.step == "test":
        run(200, args.workers, False, maxiter=1500, checkpoint=OUT / "nested_test.save")
    else:
        analyse()
