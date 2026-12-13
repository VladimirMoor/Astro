"""Posterior of the Kepler-603 N-body fit with a position-dependent Gauss-Newton sampler (simplified
manifold MALA), which follows the curved m_X - e_b ridge.

    .venv/bin/python scripts/kepler603_ridge.py test [--eps 0.5 --lam 1e-4]      # acceptance of a short chain
    .venv/bin/python scripts/kepler603_ridge.py run [--chains 11 --steps 100000 --lam 0.01]
    .venv/bin/python scripts/kepler603_ridge.py run --resume --steps 200000          # continue the same chains
    .venv/bin/python scripts/kepler603_ridge.py status                             # R-hat, tau so far
    .venv/bin/python scripts/kepler603_ridge.py analyse [--samples 400 --workers 11]

Why: the posterior is a thin, curved ridge. emcee moves along straight lines between walkers and fails
(kepler603_mcmc.py v2: 2% acceptance, truncated at sqrt(e_b) cos w_b = 0.4); dynesty misses the thin
best-fit peak (kepler603_nested.py). A fixed mixture of Laplace approximations at the profile-likelihood
points also fails (tried first; effective sample size ~1 from 10^6 draws): the likelihood is smooth and
exactly quadratic along each parameter axis, but the Gauss-Newton covariance has five directions,
combinations of the masses, of e_c and of T0_X, that are 400-2800 times wider than the single-axis
widths, and along them ln L falls by 10^2-10^4 already at half that width. These are linear degeneracies
that the second-order terms of the model break, so their real width depends on where one is on the ridge.

The sampler: at the current point x, J = d(residuals)/dx by central differences (30 likelihood calls), the
metric M(x) = J_r^T J_r / f^2 + J_d^T J_d (+ 2N for ln f) + lam I in units of the single-axis widths (the
floor lam caps the degenerate directions), the gradient g(x) from the same J. Proposal
    x' = x + eps^2/2 M(x)^-1 g(x) + eps M(x)^-1/2 z,
accepted with the Metropolis-Hastings ratio that uses M and g at x' as well (exact for any lam and eps).
Every step recomputes the metric, so the proposals turn with the ridge. eps is tuned towards 50%
acceptance during the first fifth of each chain, then fixed; that part is discarded.

Target: exactly that of kepler603_nested.py (likelihood of kepler603_mcmc.py v2: all transit times, error
factor exp(ln_f), density prior 1.2 +- 0.25 on the transit duration of b; uniform priors; sqrt(e_b) cos/sin
w_b within +-0.8; T0_b within half a period). Chains start at profile-likelihood points spread along the
ridge (m_X 125-700 M_earth and the e_b ~ 0.5 branch), so the split-R-hat across chains shows whether they
found the same distribution.
"""

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_nested as ns  # noqa: E402  (same target and bounds as the nested sampling)

mc, dyn, OUT = ns.mc, ns.dyn, ns.OUT
NAMES = ns.NAMES
LO, HI = ns.LO.copy(), ns.HI.copy()
LO[10], HI[10] = mc.LO[10], mc.HI[10]            # whole P_X range, whatever K603_PX_* say
D = len(NAMES)                                   # 16
PROFILES = ("profile_mX_down.json", "profile_mX_up.json", "profile_secw_b.json")
M_SCALE = 1.24 / 1.1
DENS_R, DENS_E = ns.DENSITY_RATIO, ns.DENSITY_ERR
# single-axis widths (1 / sqrt of the diagonal of the Gauss-Newton metric at the best profile point),
# used as units: steps of the finite differences and the scale of the floor lam
AXIS = np.array([2.68e-05, 7.31e-04, 1.18e-04, 5.81e-05, 0.142, 2.25e-04, 1.33e-03, 9.94e-04, 3.76e-04, 0.143,
                 1.68e-04, 8.73e-04, 1.05e-04, 4.06e-05, 0.200, 0.0877])


def residuals(theta):
    """Transit-time residuals divided by f, and the density-prior residual; None outside the prior."""
    if np.any(theta < LO) or np.any(theta > HI):
        return None
    p, ln_f = theta[:15], theta[15]
    eb = p[2] ** 2 + p[3] ** 2
    if eb >= 0.9 or p[7] ** 2 + p[8] ** 2 >= 0.9 or p[12] ** 2 + p[13] ** 2 >= 0.9:
        return None
    sin_w = p[3] / np.sqrt(eb) if eb > 0 else 0.0
    ratio = ((1 + eb * sin_w) / np.sqrt(1 - eb**2)) ** 3
    r = dyn.residuals(p, mc.DATA, mc.EPHEM, False)
    return r, (ratio - DENS_R) / DENS_E


def log_post(theta):
    rr = residuals(theta)
    if rr is None:
        return -np.inf
    r, d = rr
    return float(-0.5 * np.sum(r**2) * np.exp(-2 * theta[15]) - len(r) * theta[15] - 0.5 * d**2)


def geometry(theta, lam, free=None):
    """log posterior, gradient and metric at theta, all in axis units (y = theta / AXIS); with `free`, the
    gradient and metric of those coordinates only. `force` = d ln p / d m_X per M_earth (all coordinates)."""
    rr = residuals(theta)
    if rr is None:
        return None
    r, d = rr
    f2 = np.exp(2 * theta[15])
    n = len(r)
    J = np.empty((n + 1, 15))
    for k in range(15):
        dp = np.zeros(D)
        dp[k] = AXIS[k]
        a, b = residuals(theta + dp), residuals(theta - dp)
        h = 2 * AXIS[k]
        if a is None or b is None:                       # at a prior edge: one-sided difference
            if a is None and b is None:
                J[:, k] = 0.0
                continue
            a, b, h = (a or (r, d)), (b or (r, d)), AXIS[k]
        J[:n, k] = (a[0] - b[0]) / h
        J[n, k] = (a[1] - b[1]) / h
    J *= AXIS[:15]                                       # derivatives per axis unit
    lp = float(-0.5 * np.sum(r**2) / f2 - n * theta[15] - 0.5 * d**2)
    g = np.empty(D)
    g[:15] = -(J[:n].T @ r) / f2 - J[n] * d
    g[15] = (np.sum(r**2) / f2 - n) * AXIS[15]
    M = np.zeros((D, D))
    M[:15, :15] = J[:n].T @ J[:n] / f2 + np.outer(J[n], J[n])
    M[15, 15] = 2 * n * AXIS[15] ** 2
    M += lam * np.eye(D)
    force = g[14] / AXIS[14]
    if free is not None:
        g, M = g[free], M[np.ix_(free, free)]
    L = np.linalg.cholesky(M)
    return {"lp": lp, "g": g, "M": M, "L": L, "logdet": 2 * np.sum(np.log(np.diag(L))), "force": force}


def mean_of(y, G, eps):
    from scipy.linalg import cho_solve
    return y + 0.5 * eps**2 * cho_solve((G["L"], True), G["g"])


def log_q(y_to, y_from, G_from, eps):
    dv = y_to - mean_of(y_from, G_from, eps)
    return -0.5 * dv @ G_from["M"] @ dv / eps**2 + 0.5 * G_from["logdet"]


def chain(args):
    x0, steps, eps, lam, seed, tag, adapt_frac = args[:7]
    fixed = len(args) > 7 and args[7]                     # True: m_X held at its starting value
    from scipy.linalg import solve_triangular
    free = np.delete(np.arange(D), 14) if fixed else np.arange(D)
    rng = np.random.default_rng(seed)
    prev = None
    if x0 is None:                                        # continue the saved chain: last state, final eps
        prev = dict(np.load(OUT / f"ridge_chain_{tag}.npz"))
        x0, eps, lam = prev["chain"][-1], float(prev["eps"]), float(prev["lam"])
    x = np.array(x0, float)
    G = geometry(x, lam, free)
    y = x / AXIS
    out = np.empty((steps, D))
    lps = np.empty(steps)
    forces = np.empty(steps)
    acc = np.zeros(steps, bool)
    n_adapt = int(adapt_frac * steps) if prev is None else 0
    t0 = time.time()
    for i in range(steps):
        z = rng.standard_normal(len(free))
        y_new = y.copy()
        y_new[free] = mean_of(y[free], G, eps) + eps * solve_triangular(G["L"].T, z, lower=False)
        G_new = geometry(y_new * AXIS, lam, free)
        if G_new is not None:
            log_a = (G_new["lp"] - G["lp"] + log_q(y[free], y_new[free], G_new, eps)
                     - log_q(y_new[free], y[free], G, eps))
            if np.log(rng.uniform()) < log_a:
                y, G, acc[i] = y_new, G_new, True
        if i < n_adapt:                                   # Robbins-Monro towards 50% acceptance
            eps *= np.exp((float(acc[i]) - 0.5) / np.sqrt(i + 10))
        out[i], lps[i], forces[i] = y * AXIS, G["lp"], G["force"]
        if (i + 1) % 500 == 0 or i == steps - 1:
            new = {"chain": out[:i + 1], "log_post": lps[:i + 1], "force": forces[:i + 1], "acc": acc[:i + 1]}
            if prev is not None:
                new = {k: np.concatenate([prev[k][:len(prev["chain"])] if k in prev else
                                          np.full(len(prev["chain"]), np.nan), v]) for k, v in new.items()}
            np.savez(OUT / f"ridge_chain_{tag}.npz", **new, eps=eps, lam=lam,
                     n_adapt=n_adapt if prev is None else int(prev["n_adapt"]), names=NAMES)
            print(f"chain {tag}: {i + 1}/{steps}, acc {acc[max(0, i - 499):i + 1].mean():.2f}, eps {eps:.3f}, "
                  f"lp {G['lp']:.2f}, m_X {y[14] * AXIS[14]:.0f}, e_b {(y[2]**2 * AXIS[2]**2 + y[3]**2 * AXIS[3]**2):.3f}, "
                  f"{(time.time() - t0) / (i + 1) * 1e3:.0f} ms/step", flush=True)
    return tag


def starts(n_chains):
    rows = []
    for name in PROFILES:
        rows += json.loads((OUT / name).read_text())
    rows = [r for r in rows if r["chi2"] < 170]          # within ~ (Delta chi2 / f^2 < 6.5) of the best
    order = np.argsort([r["m_X"] for r in rows])
    pick = np.round(np.linspace(0, len(rows) - 1, n_chains)).astype(int)
    out = []
    for k in order[pick]:
        p = np.array(rows[k]["p"])
        n = sum(len(d[0]) for d in mc.DATA.values())
        out.append(np.append(p, 0.5 * np.log(rows[k]["chi2"] / n)))
    return out


def run(n_chains, steps, workers, eps, lam, seed, prefix, resume=False):
    x0 = [None] * n_chains if resume else starts(n_chains)
    if resume:
        seed += 1000                                      # fresh random numbers for the continuation
    args = [(x0[c], steps, eps, lam, seed + c, f"{prefix}{c:02d}", 0.2) for c in range(n_chains)]
    with Pool(min(workers, n_chains)) as pool:
        pool.map(chain, args)


def load(prefix):
    files = sorted(OUT.glob(f"ridge_chain_{prefix}[0-9][0-9].npz"))
    zs = [np.load(f) for f in files]
    n = min(len(z["chain"]) for z in zs)
    burn = max(int(zs[0]["n_adapt"]), n // 4) if n > int(zs[0]["n_adapt"]) + 2000 else n // 2   # early: provisional
    ch = np.stack([z["chain"][burn:n] for z in zs])      # (chains, steps, D)
    lp = np.stack([z["log_post"][burn:n] for z in zs])
    acc = np.mean([z["acc"][burn:n].mean() for z in zs])
    return ch, lp, acc, burn, n


def rhat_ess(ch):
    """split R-hat and a crude effective sample size (from the integrated autocorrelation) per parameter."""
    m, n, d = ch.shape
    half = n // 2
    sp = np.concatenate([ch[:, :half], ch[:, half:2 * half]], axis=0)
    W = sp.var(axis=1, ddof=1).mean(axis=0)
    B = half * sp.mean(axis=1).var(axis=0, ddof=1)
    rhat = np.sqrt(((half - 1) / half * W + B / half) / W)
    ess, taus = [], []
    nfft = 1 << (2 * n - 1).bit_length()
    for k in range(d):
        x = ch[:, :, k] - ch[:, :, k].mean()
        f = np.fft.rfft(x, nfft, axis=1)
        acf = np.fft.irfft(f * np.conj(f), nfft, axis=1)[:, :n]
        acf = (acf / acf[:, :1]).mean(axis=0)
        # Sokal's automatic window: the smallest M with M >= 5 tau(M)
        tau_m = 2 * np.cumsum(acf) - 1
        win = np.arange(n) >= 5 * tau_m
        tau = tau_m[np.argmax(win)] if win.any() else tau_m[-1]
        taus.append(tau)
        ess.append(m * n / tau)
    return rhat, np.array(ess), np.array(taus)


def status(prefix):
    ch, lp, acc, burn, n = load(prefix)
    rhat, ess, tau = rhat_ess(ch)
    print(f"{ch.shape[0]} chains x {n} steps (burn {burn}), acceptance {acc:.2f}, max ln post {lp.max():.2f}")
    for k, rh, e, t in zip(NAMES, rhat, ess, tau):
        print(f"  {k:7s} R-hat {rh:6.3f}  ESS {e:7.0f}  tau {t:7.0f}")
    eb = ch[:, :, 2] ** 2 + ch[:, :, 3] ** 2
    mj = ch[:, :, 14] * dyn.M_EARTH / dyn.M_JUP * M_SCALE
    for c in range(ch.shape[0]):
        print(f"  chain {c:2d}: m_X {np.percentile(mj[c], [16, 50, 84]).round(2)} M_J, e_b {np.percentile(eb[c], [16, 50, 84]).round(3)},"
              f" P_X {np.percentile(ch[c, :, 10], [16, 50, 84]).round(3)}, mean ln post {lp[c].mean():.1f}")
    print("all: m_X", np.percentile(mj, [2.5, 16, 50, 84, 97.5]).round(2), "e_b", np.percentile(eb, [2.5, 16, 50, 84, 97.5]).round(3),
          "P_X", np.percentile(ch[:, :, 10], [2.5, 16, 50, 84, 97.5]).round(3))


def analyse(n_samples, workers, prefix):
    import pandas as pd
    ch, lp, acc, burn, n = load(prefix)
    rhat, ess, tau = rhat_ess(ch)
    flat = ch.reshape(-1, D)
    df = pd.DataFrame(flat, columns=NAMES)
    for k, v in mc.derived(flat.T).items():
        df[k] = v
    df["f"] = np.exp(df.ln_f)
    df["m_X_jup_Mstar1.24"] = df.m_X_jup * M_SCALE
    df["m_b_Mstar1.24"] = df.m_b * M_SCALE
    df["m_c_Mstar1.24"] = df.m_c * M_SCALE
    qs = [0.025, 0.16, 0.5, 0.84, 0.975]
    quant = {k: list(df[k].quantile(qs)) for k in df.columns}
    fam = {"frac_e_b_above_0.4": float((df.e_b > 0.4).mean()), "frac_P_X_above_63.4": float((df.P_X > 63.4).mean()),
           "frac_secw_b_above_0.4": float((df.secw_b > 0.4).mean())}
    rng = np.random.default_rng(4)
    pick = rng.choice(len(flat), size=n_samples, replace=False)
    with Pool(workers) as pool:
        ev = pool.map(mc.evaluate, list(flat[pick]))
    s = df.iloc[pick].reset_index(drop=True)
    s["megno"] = [e["megno"] for e in ev]
    s["K_X_ms"] = [e["K_X_ms"] for e in ev]
    s["stable"] = s.megno.between(1.0, 2.2)
    s.to_csv(OUT / "mcmc_samples_ridge.csv", index=False)
    fut = [e["c_future"] for e in ev]
    T0c, Pc = mc.EPHEM["c"]
    forecast = []
    for k in range(min(len(f) for f in fut)):
        all_t = np.array([f[k] for f in fut])
        st_t = all_t[s.stable.values]
        nn = np.round((np.median(all_t) - T0c) / Pc)
        row = {"linear_bkjd": T0c + nn * Pc, "all": list(np.percentile(all_t, [2.5, 16, 50, 84, 97.5]))}
        if len(st_t) > 5:
            row["stable"] = list(np.percentile(st_t, [2.5, 16, 50, 84, 97.5]))
        forecast.append(row)
    summary = {"method": "position-dependent Gauss-Newton MALA (kepler603_ridge.py)", "chains": int(ch.shape[0]),
               "steps": int(n), "burn": int(burn), "acceptance": float(acc),
               "split_rhat": dict(zip(NAMES, map(float, rhat))), "ess": dict(zip(NAMES, map(float, ess))),
               "tau_steps": dict(zip(NAMES, map(float, tau))),
               "max_log_post": float(lp.max()), "posterior": quant, "families": fam,
               "n_integrated": int(n_samples), "frac_stable": float(s.stable.mean()),
               "K_X_ms": list(np.percentile(s.K_X_ms, [2.5, 16, 50, 84, 97.5])), "c_forecast": forecast}
    (OUT / "mcmc_summary_ridge.json").write_text(json.dumps(summary, indent=1, default=float))
    thin = max(1, len(flat) // 20000)
    df.iloc[::thin].to_csv(OUT / "ridge_samples.csv", index=False)
    print(f"chains {ch.shape[0]}, kept {ch.shape[1]} steps each (burn {burn}), acceptance {acc:.2f}")
    print("max split-R-hat", float(rhat.max()), "min ESS", float(ess.min()), "max ln post", float(lp.max()))
    for k, rh, e, t in zip(NAMES, rhat, ess, tau):
        print(f"  {k:7s} R-hat {rh:6.3f}  ESS {e:8.0f}  tau {t:7.0f} steps")
    for k in ("P_X", "m_X_jup_Mstar1.24", "e_b", "w_b_deg", "e_X", "m_b_Mstar1.24", "m_c_Mstar1.24", "e_c", "f"):
        print(f"{k:20s}", np.round(quant[k], 4))
    print(json.dumps({k: summary[k] for k in ("families", "frac_stable", "K_X_ms")}, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["test", "run", "status", "analyse"])
    ap.add_argument("--workers", type=int, default=11)
    ap.add_argument("--chains", type=int, default=11)
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--eps", type=float, default=0.5)
    ap.add_argument("--lam", type=float, default=1e-4)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--prefix", default="v1_")
    ap.add_argument("--samples", type=int, default=400)
    ap.add_argument("--resume", action="store_true", help="run: append --steps more steps to the saved chains")
    a = ap.parse_args()
    if a.step == "test":
        x0 = starts(3)[1]
        chain((x0, a.steps, a.eps, a.lam, a.seed, f"test_lam{a.lam:g}", 0.5))
    elif a.step == "run":
        run(a.chains, a.steps, a.workers, a.eps, a.lam, a.seed, a.prefix, a.resume)
    elif a.step == "status":
        status(a.prefix)
    else:
        analyse(a.samples, a.workers, a.prefix)
