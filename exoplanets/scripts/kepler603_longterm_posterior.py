"""Kepler-603: long integrations of MCMC posterior samples (does MEGNO-chaotic mean short-lived?).

    .venv/bin/python scripts/kepler603_longterm_posterior.py [--n-regular 16 --n-chaotic 16 --orbits 1e8 --workers 8]

Takes samples from results/kepler603/mcmc_samples_v2.csv (each already has a MEGNO value), picks n regular
(MEGNO < 2.2) and n chaotic ones at random (seeded), and integrates each with REBOUND/WHFast for --orbits orbits of
b (1e8 orbits = 5.8 Myr), coplanar and edge-on as in the fit, stopping at an escape or at a b-X approach closer than
3 mutual Hill radii (as scripts/kepler603_longterm.py does for the best solution).
Writes results/kepler603/longterm_posterior_v2.csv.
"""

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rebound

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler603_dynamics as dyn                                     # noqa: E402

YEAR = 365.25
COLS = ["P_b", "T0_b", "secw_b", "sesw_b", "m_b", "P_c", "T0_c", "secw_c", "sesw_c", "m_c",
        "P_X", "T0_X", "secw_X", "sesw_X", "m_X"]


def integrate(job):
    idx, p, orbits = job
    planets, order = dyn.planets_from(np.array(p), 90.0, 0.0)
    names = ["bcX"[i] for i in order]
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.add(m=dyn.M_STAR)
    for pl in planets:
        sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
    sim.move_to_com()
    sim.integrator = "whfast"
    sim.dt = planets[0].period / 30
    ib, iX = names.index("b") + 1, names.index("X") + 1
    hill = ((sim.particles[ib].m + sim.particles[iX].m) / (3 * dyn.M_STAR)) ** (1 / 3) * \
        0.5 * (sim.particles[ib].a + sim.particles[iX].a)
    sim.exit_min_distance = 3 * hill
    sim.exit_max_distance = 10.0
    t_end = orbits * planets[0].period
    e_max = {n: 0.0 for n in names}
    status, t_stop, start = "survived", t_end, time.time()
    for t in np.linspace(0, t_end, 2001)[1:]:
        try:
            sim.integrate(t, exact_finish_time=0)
        except (rebound.Escape, rebound.Encounter) as exc:
            status, t_stop = type(exc).__name__.lower(), sim.t
            break
        for k, n in enumerate(names, start=1):
            e_max[n] = max(e_max[n], sim.particles[k].orbit(primary=sim.particles[0]).e)
    out = {"sample": idx, "status": status, "t_years": t_stop / YEAR, "cpu_s": round(time.time() - start)}
    out.update({f"e_{n}_max": v for n, v in e_max.items()})
    print(f"sample {idx}: {status} at {t_stop / YEAR:.3g} yr ({out['cpu_s']} s)", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-regular", type=int, default=16)
    ap.add_argument("--n-chaotic", type=int, default=16)
    ap.add_argument("--orbits", type=float, default=1e8)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    s = pd.read_csv(dyn.OUT / "mcmc_samples_v2.csv")
    rng = np.random.default_rng(11)
    reg = s.index[s.megno < 2.2].to_numpy()
    cha = s.index[s.megno >= 2.2].to_numpy()
    pick = np.concatenate([rng.choice(reg, min(a.n_regular, len(reg)), replace=False),
                           rng.choice(cha, min(a.n_chaotic, len(cha)), replace=False)])
    jobs = [(int(i), s.loc[i, COLS].to_numpy(dtype=float).tolist(), a.orbits) for i in pick]
    with ProcessPoolExecutor(a.workers) as pool:
        res = pd.DataFrame(list(pool.map(integrate, jobs)))
    res = res.merge(s[["megno", "m_b", "m_X_jup", "e_b"]], left_on="sample", right_index=True)
    res.to_csv(dyn.OUT / "longterm_posterior_v2.csv", index=False)
    res["regular"] = res.megno < 2.2
    print(res.round(4).to_string(index=False))
    print(res.groupby("regular").apply(lambda g: f"{(g.status == 'survived').sum()}/{len(g)} survived, "
                                                 f"median t {g.t_years.median():.3g} yr"))


if __name__ == "__main__":
    main()
