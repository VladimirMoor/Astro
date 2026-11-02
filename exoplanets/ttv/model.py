"""Transit shape template (batman) used to time individual transits."""

import batman
import numpy as np
from scipy.optimize import least_squares

from .lightcurve import KEPLER_LONG_CADENCE


def _batman_flux(dt, period, rp, a, b, u, exp_time, supersample):
    params = batman.TransitParams()
    params.t0 = 0.0
    params.per = period
    params.rp = rp
    params.a = a
    params.inc = np.degrees(np.arccos(min(b / a, 1.0)))
    params.ecc = 0.0
    params.w = 90.0
    params.limb_dark = "quadratic"
    params.u = list(u)
    model = batman.TransitModel(params, dt, supersample_factor=supersample, exp_time=exp_time)
    return model.light_curve(params)


def template_from_duration(period, duration, depth=None, b=0.5):
    """Template with a given full duration [days] and depth [fraction].

    Catalogue shape parameters of false positives are often unusable (grazing,
    missing, a/R* < 1), so only duration and depth are taken; the depth is
    refit per transit anyway.
    """
    rp = float(np.clip(np.sqrt(depth), 0.01, 0.3)) if depth and depth > 0 else 0.05
    a = period / (np.pi * duration) * np.sqrt((1 + rp) ** 2 - b**2)
    return TransitTemplate(period, rp, max(a, 2.0), b)


class TransitTemplate:
    """Transit profile as a function of time from mid-transit, integrated over the exposure.

    Evaluated once on a fine grid and interpolated afterwards, so evaluating it
    for thousands of trial mid-times is cheap.
    """

    def __init__(self, period, rp, a, b, u=(0.4, 0.26), exp_time=KEPLER_LONG_CADENCE, supersample=7):
        self.period, self.rp, self.a, self.b, self.u = period, rp, a, b, tuple(u)
        self.exp_time, self.supersample = exp_time, supersample
        half = min(1.5, 0.45 * period)
        self._grid = np.linspace(-half, half, 6001)
        self._flux = _batman_flux(self._grid, period, rp, a, b, u, exp_time, supersample)

    def __call__(self, dt, stretch=1.0):
        """stretch > 1 makes the transit proportionally longer (same depth): a cheap duration change."""
        return np.interp(dt / stretch, self._grid, self._flux, left=1.0, right=1.0)

    @property
    def depth(self):
        return 1.0 - self._flux.min()

    @property
    def duration(self):
        """Full duration (first to fourth contact) measured on the template, days."""
        inside = self._grid[self._flux < 1.0 - 1e-7]
        return inside.max() - inside.min() if inside.size else 0.0

    @classmethod
    def fit(cls, dt, flux, initial):
        """Fit rp, a, b to a stack of transits aligned on their measured mid-times."""
        def residuals(p):
            rp, a, b = p
            return flux - _batman_flux(dt, initial.period, rp, a, b, initial.u, initial.exp_time, initial.supersample)

        x0 = [initial.rp, initial.a, initial.b]
        bounds = ([1e-3, 1.5, 0.0], [0.5, 500.0, 1.3])
        result = least_squares(residuals, x0, bounds=bounds, loss="soft_l1", f_scale=3 * np.std(flux))
        rp, a, b = result.x
        return cls(initial.period, rp, a, b, initial.u, initial.exp_time, initial.supersample)
