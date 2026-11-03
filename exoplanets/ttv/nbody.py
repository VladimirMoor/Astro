"""N-body transit-time model: transiting planets with measured times plus one unseen planet X.

Transit times come from TTVFast (Deck et al. 2014), stability from REBOUND (MEGNO).
All orbits are edge-on and coplanar unless X is given an inclination and node, so
the mass of X is m sin i. Per planet (the transiting ones in the given order, then
X) the parameters are: period [d], time of a reference transit [BKJD],
sqrt(e) cos w, sqrt(e) sin w, mass [M_Earth]. TTVFast puts the transit at true
anomaly f = 90 deg - w, which is used to turn the reference time into a mean anomaly.

The same model, written for one system only, is in scripts/kepler603_dynamics.py.
"""

import numpy as np
import pandas as pd
import rebound
import ttvfast

M_EARTH = 3.0035e-6     # Msun
M_JUP = 9.546e-4        # Msun


def load_times(result_dir, extra=None, min_gap_days=5.0):
    """Measured mid-times (flag ok) of a KOI plus, optionally, a CSV (tc, err) of times for
    epochs we did not time (e.g. Holczer et al. 2016). Returns sorted (tc, err) in days."""
    t = pd.read_csv(f"{result_dir}/transit_times.csv")
    t = t[(t.flag == "ok") & np.isfinite(t.tc_err)]
    tc, err = t.tc.values, t.tc_err.values
    if extra is not None:
        h = pd.read_csv(extra)
        far = np.min(np.abs(h.tc.values[:, None] - tc[None, :]), axis=1) > min_gap_days
        tc, err = np.concatenate([tc, h.tc.values[far]]), np.concatenate([err, h.err.values[far]])
    order = np.argsort(tc)
    return tc[order], err[order]


def load_groups(path):
    """Group timing (scripts/measure_grouped.py, group_times.csv) of a planet too shallow to time
    transit by transit: each ok group of epochs first..last shares one offset from a reference
    linear ephemeris. Returns (first, last, offset, err, t0, P) with that ephemeris."""
    g = pd.read_csv(path)
    g = g[g.flag == "ok"]
    P, t0 = np.polyfit(g.epoch, g.tc - g.offset, 1)
    return (g.epoch_first.values, g.epoch_last.values, g.offset.values, g.offset_err.values, t0, P)


class TTVSystem:
    """observed: {name: (tc, err)} for the transiting planets timed one transit at a time;
    grouped: {name: load_groups(...)} for planets timed in groups; mass_bounds: {name: (lo, hi)} in M_Earth."""

    def __init__(self, star_mass, observed, mass_bounds, x_mass_bounds=(1.0, 2.0e4), t_start=None, t_end=None,
                 ecc_max=0.4, grouped=None):
        self.star_mass = star_mass
        self.grouped = grouped or {}
        self.names = list(observed) + list(self.grouped)
        self.observed = observed
        self.mass_bounds = mass_bounds
        self.x_mass_bounds = x_mass_bounds
        self.ecc_max = ecc_max
        spans = [(tc.min(), tc.max()) for tc, _ in observed.values()]
        spans += [(t0 + P * first.min(), t0 + P * last.max()) for first, last, _, _, t0, P in self.grouped.values()]
        first = min(a for a, _ in spans)
        last = max(b for _, b in spans)
        self.t_start = t_start if t_start is not None else first - 40.0
        self.t_end = t_end if t_end is not None else last + 150.0
        self.ephem = {}
        for name, (tc, err) in observed.items():
            gaps = np.diff(tc)
            P0 = np.min(gaps[gaps > 0.5 * np.median(gaps)]) if len(gaps) else 1.0
            n = np.round((tc - tc[0]) / P0)
            P, T0 = np.polyfit(n, tc, 1, w=1 / err)
            self.ephem[name] = (T0, P)
        for name, (_, _, _, _, t0, P) in self.grouped.items():
            self.ephem[name] = (t0, P)
        self.n_params = 5 * (len(self.names) + 1)
        self.n_obs = sum(len(tc) for tc, _ in observed.values()) + sum(len(g[0]) for g in self.grouped.values())

    # --- parameters -------------------------------------------------------------------
    def mean_anomaly(self, P, T0, sc, ss):
        e = sc**2 + ss**2
        w = np.arctan2(ss, sc)
        f = np.pi / 2 - w
        E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2))
        M_tr = E - e * np.sin(E)
        return np.degrees(M_tr - 2 * np.pi * (T0 - self.t_start) / P) % 360, e, np.degrees(w)

    def planets(self, p, inc_X=90.0, node_X=0.0):
        out = []
        for k in range(len(self.names) + 1):
            P, T0, sc, ss, m = p[5 * k:5 * k + 5]
            M, e, w = self.mean_anomaly(P, T0, sc, ss)
            inc, node = (inc_X, node_X) if k == len(self.names) else (90.0, 0.0)
            out.append(ttvfast.models.Planet(mass=m * M_EARTH, period=P, eccentricity=e, inclination=inc,
                                             longnode=node, argument=w, mean_anomaly=M))
        order = np.argsort([pl.period for pl in out])
        return [out[i] for i in order], order

    def bounds(self, PX):
        lo, hi = [], []
        for name in self.names:
            T0, P = self.ephem[name]
            T0 = T0 + P * np.ceil((self.t_start + 0.5 * P - T0) / P)       # a transit just after the start
            m_lo, m_hi = self.mass_bounds[name]
            s = np.sqrt(self.ecc_max)
            lo += [P * 0.995, T0 - 0.5 * P, -s, -s, m_lo]
            hi += [P * 1.005, T0 + 0.5 * P, s, s, m_hi]
        lo += [PX * 0.97, self.t_start, -0.6, -0.6, self.x_mass_bounds[0]]
        hi += [PX * 1.03, self.t_start + 1.03 * PX, 0.6, 0.6, self.x_mass_bounds[1]]
        return np.array(lo), np.array(hi)

    def start(self, PX, phase, mX):
        x = []
        for name in self.names:
            T0, P = self.ephem[name]
            T0 = T0 + P * np.ceil((self.t_start + 0.5 * P - T0) / P)
            x += [P, T0, 0.0, 0.0, float(np.sqrt(np.prod(self.mass_bounds[name])))]
        x += [PX, self.t_start + phase * PX, 0.0, 0.0, mX]
        return np.array(x)

    # --- model ------------------------------------------------------------------------
    def transit_times(self, p, inc_X=90.0, node_X=0.0, t_end=None):
        planets, order = self.planets(p, inc_X, node_X)
        dt = min(pl.period for pl in planets) / 30
        # TTVFast's `total` is the end time of the integration, not its length
        r = ttvfast.ttvfast(planets, self.star_mass, self.t_start, dt, t_end or self.t_end)
        idx, tt = np.array(r["positions"][0]), np.array(r["positions"][2])
        good = tt > self.t_start - 1
        labels = self.names + ["X"]
        return {labels[order[i]]: np.sort(tt[good & (idx == i)]) for i in range(len(planets))}

    def residuals(self, p, inc_X=90.0, node_X=0.0):
        n_obs = self.n_obs
        if any(p[5 * k + 2] ** 2 + p[5 * k + 3] ** 2 >= 0.9 for k in range(len(p) // 5)):
            return np.full(n_obs, 1e3)
        try:
            model = self.transit_times(p, inc_X, node_X)
        except Exception:
            return np.full(n_obs, 1e3)
        res = []
        for name, (tc, err) in self.observed.items():
            mt = model[name]
            if len(mt) < 2:
                res.append(np.full(len(tc), 1e3))
                continue
            i = np.clip(np.searchsorted(mt, tc), 1, len(mt) - 1)
            nearest = np.where(np.abs(tc - mt[i - 1]) < np.abs(tc - mt[i]), mt[i - 1], mt[i])
            res.append((tc - nearest) / err)
        for name, (first, last, offset, err, t0, P) in self.grouped.items():
            mt = model[name]
            r = np.full(len(first), 1e3)
            if len(mt) >= 2:
                for i, (a, b) in enumerate(zip(first, last)):
                    lin = t0 + P * np.arange(a, b + 1)
                    j = np.clip(np.searchsorted(mt, lin), 1, len(mt) - 1)
                    nearest = np.where(np.abs(lin - mt[j - 1]) < np.abs(lin - mt[j]), mt[j - 1], mt[j])
                    r[i] = (np.mean(nearest - lin) - offset[i]) / err[i]
            res.append(r)
        return np.concatenate(res)

    def megno(self, p, orbits=1e5, inc_X=90.0, node_X=0.0):
        """MEGNO after `orbits` orbits of the innermost planet: ~2 regular, larger chaotic."""
        planets, _ = self.planets(p, inc_X, node_X)
        if any(pl.eccentricity >= 0.9 for pl in planets):
            return float("inf")
        sim = rebound.Simulation()
        sim.units = ("day", "AU", "Msun")
        sim.add(m=self.star_mass)
        for pl in planets:
            sim.add(m=pl.mass, P=pl.period, e=pl.eccentricity, inc=np.radians(pl.inclination),
                    omega=np.radians(pl.argument), Omega=np.radians(pl.longnode), M=np.radians(pl.mean_anomaly))
        sim.move_to_com()
        sim.integrator = "whfast"
        sim.dt = planets[0].period / 25
        sim.init_megno()
        sim.exit_max_distance = 10.0
        try:
            sim.integrate(orbits * planets[0].period, exact_finish_time=0)
            return float(sim.megno())
        except rebound.Escape:
            return float("inf")

    def rv_amplitude(self, p):
        """Stellar RV semi-amplitude [m/s] due to X (m sin i)."""
        P, m = p[-5], p[-1] * M_EARTH
        e = p[-3] ** 2 + p[-2] ** 2
        return 28.4329 / np.sqrt(1 - e**2) * (m / M_JUP) * (self.star_mass + m) ** (-2 / 3) * (P / 365.25) ** (-1 / 3)
