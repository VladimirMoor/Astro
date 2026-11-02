"""Linear ephemeris and O-C."""

import numpy as np
from scipy.optimize import least_squares


def fit_linear_ephemeris(epoch, tc, tc_err, robust=True):
    """Fit tc = t0 + P * epoch. Returns t0, P, and their 1-sigma errors.

    robust: soft-L1 loss on residual/error, so a few wrong transits (a sibling's
    transit, a secondary eclipse) cannot drag the period; for a smooth large TTV
    it becomes close to a least-absolute-deviation fit. Errors are the weighted
    least-squares ones.
    """
    epoch = np.asarray(epoch, dtype=float)
    A = np.stack([np.ones_like(epoch), epoch], axis=1)
    w = 1.0 / tc_err**2
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    t0, period = cov @ (A.T @ (w * tc))
    if robust and len(epoch) > 3:
        res = least_squares(lambda p: (tc - p[0] - p[1] * epoch) / tc_err, [t0, period],
                            loss="soft_l1", f_scale=3.0, x_scale=[1e-2, 1e-4])
        t0, period = res.x
    return t0, period, np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])


def o_minus_c(epoch, tc, t0, period):
    return tc - (t0 + period * epoch)
